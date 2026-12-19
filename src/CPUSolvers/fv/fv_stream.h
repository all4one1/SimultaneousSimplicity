#pragma once

#include <vector>
#include "fv_cpu_operators.h"
#include "fv_matrix.h"
#include "../iterative_solvers.h"

namespace fv_cpu
{
    struct SolverExplicitStream
    {
        GridView grid;
        Variable ksi, omega, rhs, vx, vy;
        SparseMatrix A;
        FaceField velocity, flux;
        double tau;
        std::vector<double> west, east, south, north;

        SolverExplicitStream(const Configuration& c, const Arrays& h)
            : grid(c.grid.nx, c.grid.ny, c.grid.hx, c.grid.hy),
              ksi(grid, h.ksi), omega(grid, h.omega), rhs(grid, h.rhs),
              vx(grid, h.vx), vy(grid, h.vy), tau(c.tau),
              west(grid.ny), east(grid.ny), south(grid.nx), north(grid.nx)
        {
            if (grid.N == 0 || h.N != grid.N)
                throw std::invalid_argument("Stream fields must contain nx * ny FV cells");
            velocity = FaceField(grid);
            flux = FaceField(grid);
        }

        SolverExplicitStream(const SolverExplicitStream&) = delete;
        SolverExplicitStream& operator=(const SolverExplicitStream&) = delete;

        ~SolverExplicitStream()
        {
            delete[] velocity.x;
            delete[] velocity.y;
            delete[] flux.x;
            delete[] flux.y;
        }

        void form_matrix()
        {
            const auto& g = grid;
            if (g.ny < 2 || (ksi.west.type != MathBoundary::periodic && g.nx < 2))
                throw std::invalid_argument("Quadratic wall reconstruction requires two cells normal to the wall");

            form_matrix_with_2d_laplace_FV(A, g, ksi);

            // При ksi_wall = 0 заменяем 2*ksi1/h на (9*ksi1 - ksi2)/(3*h).
            const auto quadratic_wall = [&](int first, int second, double area_over_h)
            {
                A(first, first) += area_over_h;
                A(first, second) -= area_over_h / 3.0;
            };

            for (unsigned int i = 0; i < g.nx; ++i)
            {
                quadratic_wall(g.cell(i, 0), g.cell(i, 1), g.Sy / g.hy);
                quadratic_wall(g.cell(i, g.ny - 1), g.cell(i, g.ny - 2), g.Sy / g.hy);
            }
            if (ksi.west.type == MathBoundary::periodic) return;
            for (unsigned int j = 0; j < g.ny; ++j)
            {
                quadratic_wall(g.cell(0, j), g.cell(1, j), g.Sx / g.hx);
                quadratic_wall(g.cell(g.nx - 1, j), g.cell(g.nx - 2, j), g.Sx / g.hx);
            }
        }

        // Компоненты внешней силы на единицу массы в центрах ячеек. nullptr означает ноль.
        void step(const double* force_x = nullptr, const double* force_y = nullptr)
        {
            const auto& g = grid;
            const double dt = tau / g.dV;

            wall_vorticity();
            compute_fluxes(g, omega, velocity, 1.0, flux);
            for (unsigned int j = 0; j < g.ny; ++j)
                for (unsigned int i = 0; i < g.nx; ++i)
                {
                    const auto l = g.cell(i, j);
                    omega[l] += dt * (integrated_force_curl(force_x, force_y, i, j)
                        - flux_balance(g, flux, i, j));
                    rhs[l] = omega[l] * g.dV;
                }

            // -laplace(ksi) = omega, vx = d(ksi)/dy, vy = -d(ksi)/dx.
            solver_SOR(ksi, rhs, g.N, A, 1.7);
            update_velocity();
        }

        void update_velocity()
        {
            const auto& g = grid;
            // Разности одной и той же функции тока в вершинах дают нулевой баланс по ячейке.
            for (unsigned int j = 0; j < g.ny; ++j)
                for (unsigned int i = 0; i <= g.nx; ++i)
                    velocity.x[g.xface(i, j)] = (corner(i, j + 1) - corner(i, j)) / g.hy;

            for (unsigned int j = 0; j <= g.ny; ++j)
                for (unsigned int i = 0; i < g.nx; ++i)
                    velocity.y[g.yface(i, j)] = (corner(i, j) - corner(i + 1, j)) / g.hx;

            for (unsigned int j = 0; j < g.ny; ++j)
                for (unsigned int i = 0; i < g.nx; ++i)
                {
                    const auto l = g.cell(i, j);
                    vx[l] = interpolate(velocity.x[g.xface(i, j)], velocity.x[g.xface(i + 1, j)]);
                    vy[l] = interpolate(velocity.y[g.yface(i, j)], velocity.y[g.yface(i, j + 1)]);
                }
        }

    private:
        double integrated_force_curl(const double* force_x, const double* force_y,
            unsigned int i, unsigned int j) const
        {
            // На стенке продолжаем силу значением из прилегающей ячейки.
            const Boundary wall{ MathBoundary::Neumann, 0.0 };
            const Boundary side = ksi.west.type == MathBoundary::periodic ? ksi.west : wall;
            double curl = 0.0;
            if (force_y) curl += integrated_gradient(grid, force_y, i, j, Axis::x, side, side);
            if (force_x) curl -= integrated_gradient(grid, force_x, i, j, Axis::y, wall, wall);
            return curl;
        }

        double corner(unsigned int i, unsigned int j) const
        {
            if (j == 0 || j == grid.ny) return 0.0;
            if ((i == 0 || i == grid.nx) && ksi.west.type != MathBoundary::periodic) return 0.0;
            const auto left = i == 0 ? grid.nx - 1 : i - 1;
            const auto right = i == grid.nx ? 0 : i;
            return 0.25 * (ksi[grid.cell(left, j - 1)] + ksi[grid.cell(right, j - 1)]
                         + ksi[grid.cell(left, j)] + ksi[grid.cell(right, j)]);
        }

        void wall_vorticity()
        {
            // Формула Тома: от стенки до центра первой ячейки расстояние h/2.
            const auto& g = grid;
            for (unsigned int i = 0; i < g.nx; ++i)
            {
                south[i] = -8.0 * ksi[g.cell(i, 0)] / (g.hy * g.hy);
                north[i] = -8.0 * ksi[g.cell(i, g.ny - 1)] / (g.hy * g.hy);
            }
            if (ksi.west.type == MathBoundary::periodic) return;
            for (unsigned int j = 0; j < g.ny; ++j)
            {
                west[j] = -8.0 * ksi[g.cell(0, j)] / (g.hx * g.hx);
                east[j] = -8.0 * ksi[g.cell(g.nx - 1, j)] / (g.hx * g.hx);
            }
        }
    };
}
