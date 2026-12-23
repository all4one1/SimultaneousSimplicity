#pragma once

#include <algorithm>
#include <stdexcept>
#include <utility>
#include "../../../common/types.h"
#include "../fv_cpu_operators.h"
#include "../fv_matrix.h"
#include "../../iterative_solvers.h"
#include "../../lu_solver.h"

namespace fv_cpu
{

    struct Projection
    {
        GridView grid;
        Variable p, phi, vx, vy; // p — давление, phi — потенциал проекции.
        Variable rhs, rhs_y, rhs_phi; // rhs = b_x, rhs_y = b_y.
        Variable div_star; // Дивергенция промежуточной скорости в ячейках.
        FaceField face_advection; // Нормальные компоненты для переноса через грани, без множителя площади.
        FaceField flux;

        SparseMatrix Aphi;
        double tau;
        double Re;

        Projection(const Configuration& config, const Arrays& hostptr)
        {
            const auto& g = config.grid;
            grid = GridView{g.nx, g.ny, g.hx, g.hy};

            tau = config.tau;
            Re = config.physics.Re;

            if (grid.N == 0 || (hostptr.N != 0 && hostptr.N != grid.N))
                throw std::invalid_argument("Projection fields must contain nx * ny FV cells");
            if (hostptr.p == nullptr || hostptr.vx == nullptr || hostptr.vy == nullptr)
                throw std::invalid_argument("Projection requires p, vx and vy buffers");

            p = Variable(grid, hostptr.p);
            vx = Variable(grid, hostptr.vx);
            vy = Variable(grid, hostptr.vy);

            phi = Variable(grid);

            rhs = Variable(grid);
            rhs_y = Variable(grid);
            rhs_phi = Variable(grid);
            div_star = Variable(grid);

            face_advection = FaceField(grid);
            flux = FaceField(grid);
        }

        Projection(const Projection&) = delete;
        Projection& operator=(const Projection&) = delete;

        void reset()
        {
            for (double* field : { p.f, vx.f, vy.f, phi.f })
                std::fill_n(field, grid.N, 0.0);
            std::fill_n(face_advection.x, face_advection.x_size, 0.0);
            std::fill_n(face_advection.y, face_advection.y_size, 0.0);
        }

    protected:
        ~Projection()
        {
            delete[] face_advection.x;
            delete[] face_advection.y;
            delete[] flux.x;
            delete[] flux.y;
        }

        void solve_phi()
        {
            constexpr double omega_phi = 1.895; // Подобрано для сетки 40×40.
            form_div_star();
            form_phi_rhs(rhs_phi);
            solver_SOR(phi, rhs_phi, grid.N, Aphi, omega_phi);
            normalize_phi();
        }

        void add_balanced_forces(const double* force_x, const double* force_y)
        {
            // Оба потока переноса уже учтены. До проекции храним в flux ускорение на гранях.
            auto& a = flux;
            const auto acceleration = [this](const double* force, unsigned int left, unsigned int right, double h)
            {
                double value = -gradient(p[left], p[right], h);
                if (force) value += interpolate(force[left], force[right]);
                return value;
            };

            // На неподвижной стенке нормальная сила уравновешена градиентом давления.
            for (unsigned int j = 0; j < grid.ny; ++j)
            {
                for (unsigned int i = 1; i < grid.nx; ++i)
                    a.x[grid.xface(i, j)] = acceleration(force_x, grid.cell(i - 1, j), grid.cell(i, j), grid.hx);

                double boundary = 0.0;
                if (p.west.type == MathBoundary::periodic)
                    boundary = acceleration(force_x, grid.cell(grid.nx - 1, j), grid.cell(0, j), grid.hx);
                a.x[grid.xface(0, j)] = a.x[grid.xface(grid.nx, j)] = boundary;
            }

            for (unsigned int i = 0; i < grid.nx; ++i)
            {
                for (unsigned int j = 1; j < grid.ny; ++j)
                    a.y[grid.yface(i, j)] = acceleration(force_y, grid.cell(i, j - 1), grid.cell(i, j), grid.hy);

                double boundary = 0.0;
                if (p.south.type == MathBoundary::periodic)
                    boundary = acceleration(force_y, grid.cell(i, grid.ny - 1), grid.cell(i, 0), grid.hy);
                a.y[grid.yface(i, 0)] = a.y[grid.yface(i, grid.ny)] = boundary;
            }

            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const auto l = grid.cell(i, j);
                    rhs[l] += grid.dV * interpolate(a.x[grid.xface(i, j)], a.x[grid.xface(i + 1, j)]);
                    rhs_y[l] += grid.dV * interpolate(a.y[grid.yface(i, j)], a.y[grid.yface(i, j + 1)]);
                }
        }

        void form_div_star()
        {
            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const double flow_x = grid.Sx * (face_advection.x[grid.xface(i + 1, j)]
                        - face_advection.x[grid.xface(i, j)]);
                    const double flow_y = grid.Sy * (face_advection.y[grid.yface(i, j + 1)]
                        - face_advection.y[grid.yface(i, j)]);
                    div_star[grid.cell(i, j)] = (flow_x + flow_y) / grid.dV;
                }
        }
        void form_phi_rhs(Variable& b_phi) const
        {
            // Aphi = -V * Laplace.
            const double rhs_scale = grid.dV / tau;
            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const unsigned int l = grid.cell(i, j);
                    double b = -rhs_scale * div_star[l];

                    add_diffusion_boundary_rhs(b, grid, phi, i, j, 1.0);

                    b_phi[l] = b;
                }
        }
        void normalize_phi()
        {
            if (phi.west.type == MathBoundary::Dirichlet
                || phi.east.type == MathBoundary::Dirichlet
                || phi.south.type == MathBoundary::Dirichlet
                || phi.north.type == MathBoundary::Dirichlet)
                return;

            double mean = 0.0;
            for (unsigned int l = 0; l < grid.N; ++l) mean += phi[l];
            mean /= grid.N;
            for (unsigned int l = 0; l < grid.N; ++l) phi[l] -= mean;
        }

        void form_balanced_face_velocities()
        {
            // Адаптация формулы (34) из Denner, Evrard и van Wachem (2020) — https://arxiv.org/pdf/2002.10482#page=8
            // Здесь d_f = tau, ускорение учитывает плавучесть, а поправка с прошлого шага опущена.
            //____________________________________________________________________________________//
            
            form_intermediate_face_velocities();

            // Заменяем интерполированное ускорение из центров ячеек ускорением на самой грани.
            const auto& a = flux;
            const auto correction = [this](double left, double center, double right)
            {
                return 0.5 * tau * (center - interpolate(left, right));
            };

            for (unsigned int j = 0; j < grid.ny; ++j)
            {
                for (unsigned int i = 1; i < grid.nx; ++i)
                {
                    const auto f = grid.xface(i, j);
                    face_advection.x[f] += correction(a.x[f - 1], a.x[f], a.x[f + 1]);
                }
                if (vx.west.type == MathBoundary::periodic)
                {
                    const auto west = grid.xface(0, j);
                    const auto east = grid.xface(grid.nx, j);
                    face_advection.x[west] += correction(a.x[east - 1], a.x[west], a.x[west + 1]);
                    face_advection.x[east] = face_advection.x[west];
                }
            }

            for (unsigned int i = 0; i < grid.nx; ++i)
            {
                for (unsigned int j = 1; j < grid.ny; ++j)
                {
                    const auto f = grid.yface(i, j);
                    face_advection.y[f] += correction(a.y[f - grid.nx], a.y[f], a.y[f + grid.nx]);
                }
                if (vy.south.type == MathBoundary::periodic)
                {
                    const auto south = grid.yface(i, 0);
                    const auto north = grid.yface(i, grid.ny);
                    face_advection.y[south] += correction(a.y[north - grid.nx], a.y[south], a.y[south + grid.nx]);
                    face_advection.y[north] = face_advection.y[south];
                }
            }
        }

        void form_intermediate_face_velocities()
        {
            const auto boundary_velocity_star = [](const Boundary& velocity_bc, unsigned int boundary_index,
                double cell_velocity, double opposite_velocity, double offset)
            {
                if (velocity_bc.type == MathBoundary::periodic)
                    return interpolate(cell_velocity, opposite_velocity);

                return boundary_value(velocity_bc, boundary_index, cell_velocity, 0.5 * offset);
            };

            for (unsigned int j = 0; j < grid.ny; ++j)
            {
                for (unsigned int i = 1; i < grid.nx; ++i)
                    face_advection.x[grid.xface(i, j)] = interpolate(vx[grid.cell(i - 1, j)], vx[grid.cell(i, j)]);

                const unsigned int west_cell = grid.cell(0, j);
                const unsigned int east_cell = grid.cell(grid.nx - 1, j);
                face_advection.x[grid.xface(0, j)] =
                    boundary_velocity_star(vx.west, j, vx[west_cell], vx[east_cell], -grid.hx);
                face_advection.x[grid.xface(grid.nx, j)] =
                    boundary_velocity_star(vx.east, j, vx[east_cell], vx[west_cell], grid.hx);
            }

            for (unsigned int i = 0; i < grid.nx; ++i)
            {
                for (unsigned int j = 1; j < grid.ny; ++j)
                    face_advection.y[grid.yface(i, j)] = interpolate(vy[grid.cell(i, j - 1)], vy[grid.cell(i, j)]);

                const unsigned int south_cell = grid.cell(i, 0);
                const unsigned int north_cell = grid.cell(i, grid.ny - 1);
                face_advection.y[grid.yface(i, 0)] =
                    boundary_velocity_star(vy.south, i, vy[south_cell], vy[north_cell], -grid.hy);
                face_advection.y[grid.yface(i, grid.ny)] =
                    boundary_velocity_star(vy.north, i, vy[north_cell], vy[south_cell], grid.hy);
            }
        }
        void correct_face_velocities()
        {
            const auto boundary_phi_gradient = [](const Boundary& phi_bc, unsigned int boundary_index,
                double cell_phi, double opposite_phi, double offset)
            {
                if (phi_bc.type == MathBoundary::periodic)
                    return gradient(cell_phi, opposite_phi, offset);
                if (phi_bc.type == MathBoundary::Neumann)
                    return phi_bc.at(boundary_index);

                const double cell_to_face = 0.5 * offset;
                const double face_phi = boundary_value(phi_bc, boundary_index, cell_phi, cell_to_face);
                return gradient(cell_phi, face_phi, cell_to_face);
            };

            // Вертикальные грани. Скорости направлены вдоль +x.
            for (unsigned int j = 0; j < grid.ny; ++j)
            {
                for (unsigned int i = 1; i < grid.nx; ++i)
                {
                    const unsigned int left_cell = grid.cell(i - 1, j);
                    const unsigned int right_cell = grid.cell(i, j);
                    const double dphi_dx = gradient(phi[left_cell], phi[right_cell], grid.hx);
                    face_advection.x[grid.xface(i, j)] -= tau * dphi_dx;
                }

                const unsigned int west_cell = grid.cell(0, j);
                const unsigned int east_cell = grid.cell(grid.nx - 1, j);
                face_advection.x[grid.xface(0, j)] -=
                    tau * boundary_phi_gradient(phi.west, j, phi[west_cell], phi[east_cell], -grid.hx);
                face_advection.x[grid.xface(grid.nx, j)] -=
                    tau * boundary_phi_gradient(phi.east, j, phi[east_cell], phi[west_cell], grid.hx);
            }

            // Горизонтальные грани. Скорости направлены вдоль +y.
            for (unsigned int i = 0; i < grid.nx; ++i)
            {
                for (unsigned int j = 1; j < grid.ny; ++j)
                {
                    const unsigned int bottom_cell = grid.cell(i, j - 1);
                    const unsigned int top_cell = grid.cell(i, j);
                    const double dphi_dy = gradient(phi[bottom_cell], phi[top_cell], grid.hy);
                    face_advection.y[grid.yface(i, j)] -= tau * dphi_dy;
                }

                const unsigned int south_cell = grid.cell(i, 0);
                const unsigned int north_cell = grid.cell(i, grid.ny - 1);
                face_advection.y[grid.yface(i, 0)] -=
                    tau * boundary_phi_gradient(phi.south, i, phi[south_cell], phi[north_cell], -grid.hy);
                face_advection.y[grid.yface(i, grid.ny)] -=
                    tau * boundary_phi_gradient(phi.north, i, phi[north_cell], phi[south_cell], grid.hy);
            }
        }
        void correct_velocity()
        {
            const double scale = tau / grid.dV;
            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const unsigned int l = grid.cell(i, j);
                    vx[l] -= scale * integrated_gradient(grid, phi, i, j, Axis::x);
                    vy[l] -= scale * integrated_gradient(grid, phi, i, j, Axis::y);
                }
        }
    };

    struct SolverImplicitProjection : Projection
    {
        // Как и прежде, массивы phi, rhs, rhs_y, rhs_phi и div_star освобождает вызывающий код.
        using Projection::Projection;
        SparseMatrix Aux, Auy;

        void form_matrices()
        {
            form_matrix_with_2d_laplace_FV(Aux, grid, vx, 1.0 / Re, tau);
            form_matrix_with_2d_laplace_FV(Auy, grid, vy, 1.0 / Re, tau);
            form_matrix_with_2d_laplace_FV(Aphi, grid, phi);
        }

        // Компоненты внешней силы на единицу массы в центрах ячеек. nullptr означает ноль.
        void step_balanced(const double* force_x = nullptr, const double* force_y = nullptr)
        {
            // 1. Промежуточные скорости.
            form_balanced_momentum_rhs(force_x, force_y);

            solver_SOR(vx, rhs, grid.N, Aux, omega_velocity);
            solver_SOR(vy, rhs_y, grid.N, Auy, omega_velocity);

            form_balanced_face_velocities();

            // 2. Потенциал проекции.
            solve_phi();

            // 3. Давление и коррекция скоростей.
            update_pressure_from_cell_velocities();
            correct_face_velocities();
            correct_velocity();
        }

        void step_basic(const double* force_x = nullptr, const double* force_y = nullptr)
        {
            // 1. Промежуточные скорости и их дивергенция.
            // Оба b строятся по старым полям, до решения Aux * ux = rhs и Auy * uy = rhs_y.
            form_momentum_rhs(vx, rhs, Axis::x, force_x);
            form_momentum_rhs(vy, rhs_y, Axis::y, force_y);

            solver_SOR(vx, rhs, grid.N, Aux, omega_velocity);
            solver_SOR(vy, rhs_y, grid.N, Auy, omega_velocity);

            form_intermediate_face_velocities();

            // 2. Потенциал проекции.
            solve_phi();

            // 3. Коррекция скоростей.
            correct_face_velocities();
            correct_velocity();

            // 4. Вращательная поправка давления.
            update_pressure();
        }

    private:
        static constexpr double omega_velocity = 1.0;

        void form_balanced_momentum_rhs(const double* force_x, const double* force_y)
        {
            form_transport_rhs(vx, rhs);
            form_transport_rhs(vy, rhs_y);
            add_balanced_forces(force_x, force_y);
        }

        void form_transport_rhs(const Variable& component, Variable& b)
        {
            compute_fluxes(grid, component, face_advection, 0.0, flux);
            const double gamma = 1.0 / Re;

            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const auto l = grid.cell(i, j);
                    b[l] = grid.dV / tau * component[l] - flux_balance(grid, flux, i, j);

                    add_diffusion_boundary_rhs(b[l], grid, component, i, j, gamma);
                }
        }

        void form_momentum_rhs(const Variable& component, Variable& b, Axis direction, const double* force)
        {
            // gamma = 0: только явная конвекция, без повторного учёта вязкости.
            compute_fluxes(grid, component, face_advection, 0.0, flux);
            const double gamma = 1.0 / Re;

            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    unsigned int l = grid.cell(i, j);
                    double pressure_force = integrated_gradient(grid, p, i, j, direction);

                    b[l] = grid.dV / tau * component[l]
                        - flux_balance(grid, flux, i, j)
                        - pressure_force;

                    if (force) b[l] += grid.dV * force[l];

                    add_diffusion_boundary_rhs(b[l], grid, component, i, j, gamma);
                }
        }

        void update_pressure_from_cell_velocities()
        {
            // Для вращательной поправки нужна дивергенция промежуточных скоростей до поправки на гранях.
            const double scale = 1.0 / (Re * grid.dV);
            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const auto l = grid.cell(i, j);
                    p[l] += phi[l] - scale * integrated_divergence(grid, vx, vy, i, j);
                }
        }

        void update_pressure()
        {
            const double inv_Re = 1.0 / Re;
            for (unsigned int l = 0; l < grid.N; ++l)
                p[l] += phi[l] - inv_Re * div_star[l];
        }
    };

    // Классическая проекция. Явный шаг по скорости, затем уравнение Пуассона для p.
    struct SolverExplicitProjection
    {
        GridView grid;
        Variable p, vx, vy, rhs_p;
        FaceField face_advection, flux;
        SparseMatrix Ap;
        double tau, Re;

        SolverExplicitProjection(const Configuration& c, const Arrays& h)
            : grid(c.grid.nx, c.grid.ny, c.grid.hx, c.grid.hy),
              p(grid, h.p), vx(grid, h.vx), vy(grid, h.vy), tau(c.tau), Re(c.physics.Re)
        {
            if (grid.N == 0 || (h.N != 0 && h.N != grid.N))
                throw std::invalid_argument("Projection fields must contain nx * ny FV cells");
            if (h.p == nullptr || h.vx == nullptr || h.vy == nullptr)
                throw std::invalid_argument("Projection requires p, vx and vy buffers");

            rhs_p = Variable(grid);
            face_advection = FaceField(grid);
            flux = FaceField(grid);
        }

        SolverExplicitProjection(const SolverExplicitProjection&) = delete;
        SolverExplicitProjection& operator=(const SolverExplicitProjection&) = delete;

        ~SolverExplicitProjection()
        {
            delete[] rhs_p.f;
            delete[] face_advection.x;
            delete[] face_advection.y;
            delete[] flux.x;
            delete[] flux.y;
        }

        void reset()
        {
            for (double* field : { p.f, vx.f, vy.f })
                std::fill_n(field, grid.N, 0.0);
            std::fill_n(face_advection.x, face_advection.x_size, 0.0);
            std::fill_n(face_advection.y, face_advection.y_size, 0.0);
        }

        void form_matrices()
        {
            form_matrix_with_2d_laplace_FV(Ap, grid, p);
            form_intermediate_face_velocities();
        }

        void step(const double* force_x = nullptr, const double* force_y = nullptr)
        {
            // Обе компоненты переносятся скоростями на гранях со старого слоя.
            advance_transport(vx);
            advance_transport(vy);
            form_intermediate_face_velocities();
            add_forces(force_x, force_y);

            solve_pressure();
            correct_face_velocities();
            correct_velocity();
        }

    private:
        void advance_transport(Variable& component)
        {
            compute_fluxes(grid, component, face_advection, 1.0 / Re, flux);
            const double scale = tau / grid.dV;
            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                    component[grid.cell(i, j)] -= scale * flux_balance(grid, flux, i, j);
        }

        void form_intermediate_face_velocities()
        {
            const auto boundary_velocity_star = [](const Boundary& velocity_bc, unsigned int boundary_index,
                double cell_velocity, double opposite_velocity, double offset)
            {
                if (velocity_bc.type == MathBoundary::periodic)
                    return interpolate(cell_velocity, opposite_velocity);

                return boundary_value(velocity_bc, boundary_index, cell_velocity, 0.5 * offset);
            };

            for (unsigned int j = 0; j < grid.ny; ++j)
            {
                for (unsigned int i = 1; i < grid.nx; ++i)
                    face_advection.x[grid.xface(i, j)] = interpolate(vx[grid.cell(i - 1, j)], vx[grid.cell(i, j)]);

                const unsigned int west_cell = grid.cell(0, j);
                const unsigned int east_cell = grid.cell(grid.nx - 1, j);
                face_advection.x[grid.xface(0, j)] =
                    boundary_velocity_star(vx.west, j, vx[west_cell], vx[east_cell], -grid.hx);
                face_advection.x[grid.xface(grid.nx, j)] =
                    boundary_velocity_star(vx.east, j, vx[east_cell], vx[west_cell], grid.hx);
            }

            for (unsigned int i = 0; i < grid.nx; ++i)
            {
                for (unsigned int j = 1; j < grid.ny; ++j)
                    face_advection.y[grid.yface(i, j)] = interpolate(vy[grid.cell(i, j - 1)], vy[grid.cell(i, j)]);

                const unsigned int south_cell = grid.cell(i, 0);
                const unsigned int north_cell = grid.cell(i, grid.ny - 1);
                face_advection.y[grid.yface(i, 0)] =
                    boundary_velocity_star(vy.south, i, vy[south_cell], vy[north_cell], -grid.hy);
                face_advection.y[grid.yface(i, grid.ny)] =
                    boundary_velocity_star(vy.north, i, vy[north_cell], vy[south_cell], grid.hy);
            }
        }

        void add_forces(const double* force_x, const double* force_y)
        {
            // Силу и градиент давления усредняем с одних и тех же граней.
            // На стенке нормальная скорость уже задана.
            if (force_x)
                for (unsigned int j = 0; j < grid.ny; ++j)
                {
                    const bool periodic_x = vx.west.type == MathBoundary::periodic;
                    for (unsigned int i = periodic_x ? 0 : 1; i < grid.nx; ++i)
                    {
                        const auto left = grid.cell(i == 0 ? grid.nx - 1 : i - 1, j);
                        const auto right = grid.cell(i, j);
                        const double du = tau * interpolate(force_x[left], force_x[right]);
                        face_advection.x[grid.xface(i, j)] += du;
                        vx[left] += 0.5 * du;
                        vx[right] += 0.5 * du;
                    }
                    if (periodic_x)
                        face_advection.x[grid.xface(grid.nx, j)] = face_advection.x[grid.xface(0, j)];
                }

            if (force_y)
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const bool periodic_y = vy.south.type == MathBoundary::periodic;
                    for (unsigned int j = periodic_y ? 0 : 1; j < grid.ny; ++j)
                    {
                        const auto bottom = grid.cell(i, j == 0 ? grid.ny - 1 : j - 1);
                        const auto top = grid.cell(i, j);
                        const double dv = tau * interpolate(force_y[bottom], force_y[top]);
                        face_advection.y[grid.yface(i, j)] += dv;
                        vy[bottom] += 0.5 * dv;
                        vy[top] += 0.5 * dv;
                    }
                    if (periodic_y)
                        face_advection.y[grid.yface(i, grid.ny)] = face_advection.y[grid.yface(i, 0)];
                }
        }

        void solve_pressure()
        {
            // Ap = -V * Laplace, правая часть равна -V * div(u*) / tau.
            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const auto l = grid.cell(i, j);
                    const double flow_x = grid.Sx * (face_advection.x[grid.xface(i + 1, j)]
                        - face_advection.x[grid.xface(i, j)]);
                    const double flow_y = grid.Sy * (face_advection.y[grid.yface(i, j + 1)]
                        - face_advection.y[grid.yface(i, j)]);
                    rhs_p[l] = -(flow_x + flow_y) / tau;
                    add_diffusion_boundary_rhs(rhs_p[l], grid, p, i, j, 1.0);
                }

            constexpr double omega_p = 1.895;
            solver_SOR(p, rhs_p, grid.N, Ap, omega_p);
            normalize_pressure();
        }

        void normalize_pressure()
        {
            if (p.west.type == MathBoundary::Dirichlet
                || p.east.type == MathBoundary::Dirichlet
                || p.south.type == MathBoundary::Dirichlet
                || p.north.type == MathBoundary::Dirichlet)
                return;

            double mean = 0.0;
            for (unsigned int l = 0; l < grid.N; ++l) mean += p[l];
            mean /= grid.N;
            for (unsigned int l = 0; l < grid.N; ++l) p[l] -= mean;
        }

        void correct_face_velocities()
        {
            const auto boundary_p_gradient = [](const Boundary& p_bc, unsigned int boundary_index,
                double cell_p, double opposite_p, double offset)
            {
                if (p_bc.type == MathBoundary::periodic)
                    return gradient(cell_p, opposite_p, offset);
                if (p_bc.type == MathBoundary::Neumann)
                    return p_bc.at(boundary_index);

                const double cell_to_face = 0.5 * offset;
                const double face_p = boundary_value(p_bc, boundary_index, cell_p, cell_to_face);
                return gradient(cell_p, face_p, cell_to_face);
            };

            // Вертикальные грани. Скорости направлены вдоль +x.
            for (unsigned int j = 0; j < grid.ny; ++j)
            {
                for (unsigned int i = 1; i < grid.nx; ++i)
                {
                    const unsigned int left_cell = grid.cell(i - 1, j);
                    const unsigned int right_cell = grid.cell(i, j);
                    const double dp_dx = gradient(p[left_cell], p[right_cell], grid.hx);
                    face_advection.x[grid.xface(i, j)] -= tau * dp_dx;
                }

                const unsigned int west_cell = grid.cell(0, j);
                const unsigned int east_cell = grid.cell(grid.nx - 1, j);
                face_advection.x[grid.xface(0, j)] -=
                    tau * boundary_p_gradient(p.west, j, p[west_cell], p[east_cell], -grid.hx);
                face_advection.x[grid.xface(grid.nx, j)] -=
                    tau * boundary_p_gradient(p.east, j, p[east_cell], p[west_cell], grid.hx);
            }

            // Горизонтальные грани. Скорости направлены вдоль +y.
            for (unsigned int i = 0; i < grid.nx; ++i)
            {
                for (unsigned int j = 1; j < grid.ny; ++j)
                {
                    const unsigned int bottom_cell = grid.cell(i, j - 1);
                    const unsigned int top_cell = grid.cell(i, j);
                    const double dp_dy = gradient(p[bottom_cell], p[top_cell], grid.hy);
                    face_advection.y[grid.yface(i, j)] -= tau * dp_dy;
                }

                const unsigned int south_cell = grid.cell(i, 0);
                const unsigned int north_cell = grid.cell(i, grid.ny - 1);
                face_advection.y[grid.yface(i, 0)] -=
                    tau * boundary_p_gradient(p.south, i, p[south_cell], p[north_cell], -grid.hy);
                face_advection.y[grid.yface(i, grid.ny)] -=
                    tau * boundary_p_gradient(p.north, i, p[north_cell], p[south_cell], grid.hy);
            }
        }
        void correct_velocity()
        {
            const double scale = tau / grid.dV;
            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const unsigned int l = grid.cell(i, j);
                    vx[l] -= scale * integrated_gradient(grid, p, i, j, Axis::x);
                    vy[l] -= scale * integrated_gradient(grid, p, i, j, Axis::y);
                }
        }
    };
}


