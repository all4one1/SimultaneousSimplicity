#pragma once

#include "../fv_cpu_operators.h"
#include "../fv_matrix.h"
#include "../../iterative_solvers.h"

namespace fv_cpu
{
    // dT/dt + div(u T) = (1/Pr) * laplace(T). Диффузия неявная, перенос явный.
    struct SolverImplicitHeat
    {
        GridView grid;
        Variable T, rhs;
        FaceField flux;
        SparseMatrix AT;
        double tau, gamma;

        SolverImplicitHeat(const Configuration& config, const Arrays& hostptr)
        {
            const auto& g = config.grid;
            grid = GridView{g.nx, g.ny, g.hx, g.hy};
            if (grid.N == 0 || (hostptr.N != 0 && hostptr.N != grid.N))
                throw std::invalid_argument("Heat fields must contain nx * ny FV cells");

            tau = config.tau;
            gamma = 1.0 / config.physics.Pr;

            T = Variable(grid, hostptr.T);
            rhs = Variable(grid, hostptr.rhs);

            const auto xbc = config.xbc == periodic ? MathBoundary::periodic : MathBoundary::Neumann;
            T.west = T.east = { xbc, 0.0 };
            T.south = { MathBoundary::Dirichlet, 1.0 };
            T.north = { MathBoundary::Dirichlet, 0.0 };

            form_matrix_with_2d_laplace_FV(AT, grid, T, gamma, tau);
            flux = FaceField(grid);
        }

        SolverImplicitHeat(const SolverImplicitHeat&) = delete;
        SolverImplicitHeat& operator=(const SolverImplicitHeat&) = delete;

        ~SolverImplicitHeat()
        {
            delete[] flux.x;
            delete[] flux.y;
        }

        void form_rhs(const FaceField* face_advection = nullptr)
        {
            if (face_advection)
                compute_fluxes(grid, T, *face_advection, 0.0, flux);

            const double scale = grid.dV / tau;
            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const unsigned int l = grid.cell(i, j);
                    rhs[l] = scale * T[l];

                    if (face_advection)
                        rhs[l] -= flux_balance(grid, flux, i, j);

                    if (i == 0)
                        rhs[l] += diffusion_boundary_rhs(T.west, j, gamma, 0.5 * grid.hx, grid.Sx);
                    if (i + 1 == grid.nx)
                        rhs[l] += diffusion_boundary_rhs(T.east, j, gamma, 0.5 * grid.hx, grid.Sx);
                    if (j == 0)
                        rhs[l] += diffusion_boundary_rhs(T.south, i, gamma, 0.5 * grid.hy, grid.Sy);
                    if (j + 1 == grid.ny)
                        rhs[l] += diffusion_boundary_rhs(T.north, i, gamma, 0.5 * grid.hy, grid.Sy);
                }
        }

        void step(const FaceField* face_advection = nullptr)
        {
            form_rhs(face_advection);
            solver_Gauss_Seidel(T, rhs, grid.N, AT);
        }
    };
}
