#pragma once

#include "../fv_cpu_operators.h"
#include "../fv_matrix.h"
#include "../../iterative_solvers.h"

namespace fv_cpu
{
    // dT/dt + div(u T) = (1/Pr) * laplace(T). Оба потока явные.
    struct SolverExplicitHeat
    {
        GridView grid;
        Variable T;
        FaceField flux;
        double tau, gamma;

        SolverExplicitHeat(const Configuration& c, const Arrays& h)
            : grid(c.grid.nx, c.grid.ny, c.grid.hx, c.grid.hy),
              T(grid, h.T), tau(c.tau), gamma(1.0 / c.physics.Pr)
        {
            if (grid.N == 0 || (h.N != 0 && h.N != grid.N))
                throw std::invalid_argument("Heat fields must contain nx * ny FV cells");
            flux = FaceField(grid);
        }

        SolverExplicitHeat(const SolverExplicitHeat&) = delete;
        SolverExplicitHeat& operator=(const SolverExplicitHeat&) = delete;

        ~SolverExplicitHeat()
        {
            delete[] flux.x;
            delete[] flux.y;
        }

        void step(const FaceField& face_advection)
        {
            compute_fluxes(grid, T, face_advection, gamma, flux);
            const double dt = tau / grid.dV;
            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                    T[grid.cell(i, j)] -= dt * flux_balance(grid, flux, i, j);
        }
    };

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

            flux = FaceField(grid);
        }

        void form_matrix()
        {
            form_matrix_with_2d_laplace_FV(AT, grid, T, gamma, tau);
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

                    add_diffusion_boundary_rhs(rhs[l], grid, T, i, j, gamma);
                }
        }

        void step(const FaceField* face_advection = nullptr)
        {
            form_rhs(face_advection);
            solver_SOR(T, rhs, grid.N, AT, 1.0);
        }
    };
}
