#pragma once

#include <stdexcept>
#include <utility>
#include "../../common/types.h"
#include "fv_cpu_operators.h"
#include "fv_matrix.h"
#include "../iterative_solvers.h"

namespace fv_cpu
{

    struct SolverImplicitProjection
    {
        GridView grid;
        Variable T, p, phi, vx, vy; // p — давление, phi — потенциал проекции.
        Variable rhs, rhs_y, rhs_phi; // rhs = b_x, rhs_y = b_y.
        Variable div_star; // Дивергенция промежуточной скорости в ячейках.
        FaceField face_advection; // Нормальные компоненты для переноса через грани, без множителя площади.
        FaceField flux;

        SparseMatrix Aux, Auy, Aphi;
        double tau;
        double Re, Ra, Pr;

        SolverImplicitProjection(const Configuration& config, const Arrays& hostptr)
        {
            const auto& g = config.grid;
            grid = GridView{g.nx, g.ny, g.hx, g.hy};

            tau = config.tau;
            Re = config.physics.Re;
            Ra = config.physics.Ra;
            Pr = config.physics.Pr;

            if (hostptr.N != 0 && hostptr.N != grid.N)
                throw std::invalid_argument("Projection fields must contain nx * ny FV cells");
            if (hostptr.T == nullptr || hostptr.p == nullptr
                || hostptr.vx == nullptr || hostptr.vy == nullptr)
                throw std::invalid_argument("Projection requires T, p, vx and vy buffers");

            T = Variable(grid, hostptr.T);
            p = Variable(grid, hostptr.p);
            vx = Variable(grid, hostptr.vx);
            vy = Variable(grid, hostptr.vy);

            T.west = { MathBoundary::Neumann, 0.0 };
            T.east = { MathBoundary::Neumann, 0.0 };
            T.south = { MathBoundary::Dirichlet, 1.0 };
            T.north = { MathBoundary::Dirichlet, 0.0 };

            vx.west = { MathBoundary::Dirichlet, 0.0 };
            vx.east = { MathBoundary::Dirichlet, 0.0 };
            vx.south = { MathBoundary::Dirichlet, 0.0 };
            vx.north = { MathBoundary::Dirichlet, 0.0 };

            vy.west = { MathBoundary::Dirichlet, 0.0 };
            vy.east = { MathBoundary::Dirichlet, 0.0 };
            vy.south = { MathBoundary::Dirichlet, 0.0 };
            vy.north = { MathBoundary::Dirichlet, 0.0 };

 
            phi = Variable(grid);
            phi.west =  { MathBoundary::Neumann, 0.0 };
            phi.east =  { MathBoundary::Neumann, 0.0 };
            phi.south = { MathBoundary::Neumann, 0.0 };
            phi.north = { MathBoundary::Neumann, 0.0 };

            form_matrix_with_2d_laplace_FV(Aux, grid, vx, 1.0 / Re, tau);
            form_matrix_with_2d_laplace_FV(Auy, grid, vy, 1.0 / Re, tau);
            form_matrix_with_2d_laplace_FV(Aphi, grid, phi);

            // После создания решателя эти массивы освобождает вызывающий код.
            rhs = Variable(grid);
            rhs_y = Variable(grid);
            rhs_phi = Variable(grid);
            div_star = Variable(grid);

            face_advection.x_size = flux.x_size = (grid.nx + 1) * grid.ny;
            face_advection.y_size = flux.y_size = grid.nx * (grid.ny + 1);
            face_advection.x = new double[face_advection.x_size] {};
            face_advection.y = new double[face_advection.y_size] {};
            flux.x = new double[flux.x_size];
            flux.y = new double[flux.y_size];
            
        }

        void solve_step_thermal_convection()
        {
            // 1. Промежуточные скорости и их дивергенция.
            // Оба b строятся по старым полям, до решения Aux * ux = rhs и Auy * uy = rhs_y.
            form_momentum_rhs(vx, rhs, Axis::x);
            form_momentum_rhs(vy, rhs_y, Axis::y);

            solver_Gauss_Seidel(vx, rhs, grid.N, Aux);
            solver_Gauss_Seidel(vy, rhs_y, grid.N, Auy);

            form_intermediate_face_velocities();
            form_div_star();

            // 2. Потенциал проекции.
            form_phi_rhs(rhs_phi);
            solver_Gauss_Seidel(phi, rhs_phi, grid.N, Aphi);
            normalize_phi();

            // 3. Коррекция скоростей.
            correct_face_velocities();
            correct_velocity();

            // 4. Вращательная поправка давления.
            update_pressure();
        }

    private:
        void form_momentum_rhs(const Variable& component, Variable& b, Axis direction)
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

                    if (i == 0)
                        b[l] += diffusion_boundary_rhs(component.west, j, gamma, 0.5 * grid.hx, grid.Sx);
                    if (i + 1 == grid.nx)
                        b[l] += diffusion_boundary_rhs(component.east, j, gamma, 0.5 * grid.hx, grid.Sx);
                    if (j == 0)
                        b[l] += diffusion_boundary_rhs(component.south, i, gamma, 0.5 * grid.hy, grid.Sy);
                    if (j + 1 == grid.ny)
                        b[l] += diffusion_boundary_rhs(component.north, i, gamma, 0.5 * grid.hy, grid.Sy);

                    // Та же нормировка плавучести, что и в существующем решателе.
                    if (direction == Axis::y) b[l] += grid.dV * Ra / Pr * T[l];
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

                    if (i == 0)
                        b += diffusion_boundary_rhs(phi.west, j, 1.0, 0.5 * grid.hx, grid.Sx);
                    if (i + 1 == grid.nx)
                        b += diffusion_boundary_rhs(phi.east, j, 1.0, 0.5 * grid.hx, grid.Sx);
                    if (j == 0)
                        b += diffusion_boundary_rhs(phi.south, i, 1.0, 0.5 * grid.hy, grid.Sy);
                    if (j + 1 == grid.ny)
                        b += diffusion_boundary_rhs(phi.north, i, 1.0, 0.5 * grid.hy, grid.Sy);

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
        void form_intermediate_face_velocities()
        {
            const auto boundary_velocity_star = [](const Boundary& velocity_bc, unsigned int boundary_index,
                double cell_velocity, double opposite_velocity, double cell_spacing)
            {
                if (velocity_bc.type == MathBoundary::periodic)
                    return interpolate(cell_velocity, opposite_velocity);

                return boundary_value(velocity_bc, boundary_index, cell_velocity, 0.5 * cell_spacing);
            };

            for (unsigned int j = 0; j < grid.ny; ++j)
            {
                for (unsigned int i = 1; i < grid.nx; ++i)
                    face_advection.x[grid.xface(i, j)] = interpolate(vx[grid.cell(i - 1, j)], vx[grid.cell(i, j)]);

                const unsigned int west_cell = grid.cell(0, j);
                const unsigned int east_cell = grid.cell(grid.nx - 1, j);
                face_advection.x[grid.xface(0, j)] =
                    boundary_velocity_star(vx.west, j, vx[west_cell], vx[east_cell], grid.hx);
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
                    boundary_velocity_star(vy.south, i, vy[south_cell], vy[north_cell], grid.hy);
                face_advection.y[grid.yface(i, grid.ny)] =
                    boundary_velocity_star(vy.north, i, vy[north_cell], vy[south_cell], grid.hy);
            }
        }
        void correct_face_velocities()
        {
            const auto outward_phi_gradient = [](const Boundary& phi_bc, unsigned int boundary_index,
                double cell_phi, double opposite_phi, double cell_spacing)
            {
                if (phi_bc.type == MathBoundary::periodic)
                    return gradient(cell_phi, opposite_phi, cell_spacing);
                if (phi_bc.type == MathBoundary::Neumann)
                    return phi_bc.at(boundary_index);

                const double cell_to_face = 0.5 * cell_spacing;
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
                // На западной границе внешняя нормаль направлена против +x.
                face_advection.x[grid.xface(0, j)] +=
                    tau * outward_phi_gradient(phi.west, j, phi[west_cell], phi[east_cell], grid.hx);
                face_advection.x[grid.xface(grid.nx, j)] -=
                    tau * outward_phi_gradient(phi.east, j, phi[east_cell], phi[west_cell], grid.hx);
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
                // На южной границе внешняя нормаль направлена против +y.
                face_advection.y[grid.yface(i, 0)] +=
                    tau * outward_phi_gradient(phi.south, i, phi[south_cell], phi[north_cell], grid.hy);
                face_advection.y[grid.yface(i, grid.ny)] -=
                    tau * outward_phi_gradient(phi.north, i, phi[north_cell], phi[south_cell], grid.hy);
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
        void update_pressure()
        {
            const double inv_Re = 1.0 / Re;
            for (unsigned int l = 0; l < grid.N; ++l)
                p[l] += phi[l] - inv_Re * div_star[l];
        }
    };


}


