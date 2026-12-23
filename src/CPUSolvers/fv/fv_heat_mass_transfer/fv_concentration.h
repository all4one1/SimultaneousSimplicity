#pragma once

#include "../fv_cpu_operators.h"
#include "../fv_matrix.h"
#include "../../iterative_solvers.h"

namespace fv_cpu
{
    // dC/dt + div(u C) = (1/Sc) * laplace(C - psi*T).
    struct SolverExplicitConcentration
    {
        GridView grid;
        Variable C, T;
        FaceField flux;
        double tau, gamma, psi;

        SolverExplicitConcentration(const Configuration& c, const Arrays& h,
            double* concentration, double Sc, double psi_)
            : grid(c.grid.nx, c.grid.ny, c.grid.hx, c.grid.hy),
              C(grid, concentration), T(grid, h.T), flux(grid),
              tau(c.tau), gamma(1.0 / Sc), psi(psi_)
        {}

        SolverExplicitConcentration(const SolverExplicitConcentration&) = delete;
        SolverExplicitConcentration& operator=(const SolverExplicitConcentration&) = delete;

        ~SolverExplicitConcentration()
        {
            delete[] flux.x;
            delete[] flux.y;
        }

        void step(const FaceField& face_advection)
        {
            compute_fluxes(grid, C, face_advection, gamma, flux);
            if (psi != 0.0) add_soret_fluxes();

            const double dt = tau / grid.dV;
            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                    C[grid.cell(i, j)] -= dt * flux_balance(grid, flux, i, j);
        }

    private:
        void add_soret_fluxes()
        {
            // На непроницаемых стенках нулевой суммарный поток уже задан в compute_fluxes.
            const double ax = gamma * psi * grid.Sx / grid.hx;
            const double ay = gamma * psi * grid.Sy / grid.hy;
            for (unsigned int j = 0; j < grid.ny; ++j)
            {
                for (unsigned int i = 1; i < grid.nx; ++i)
                    flux.x[grid.xface(i, j)] += ax * (T[grid.cell(i, j)] - T[grid.cell(i - 1, j)]);

                if (C.west.type == MathBoundary::periodic)
                {
                    flux.x[grid.xface(0, j)] += ax * (T[grid.cell(0, j)] - T[grid.cell(grid.nx - 1, j)]);
                    flux.x[grid.xface(grid.nx, j)] = flux.x[grid.xface(0, j)];
                }
            }

            for (unsigned int i = 0; i < grid.nx; ++i)
            {
                for (unsigned int j = 1; j < grid.ny; ++j)
                    flux.y[grid.yface(i, j)] += ay * (T[grid.cell(i, j)] - T[grid.cell(i, j - 1)]);

                if (C.south.type == MathBoundary::periodic)
                {
                    flux.y[grid.yface(i, 0)] += ay * (T[grid.cell(i, 0)] - T[grid.cell(i, grid.ny - 1)]);
                    flux.y[grid.yface(i, grid.ny)] = flux.y[grid.yface(i, 0)];
                }
            }
        }
    };

    struct SolverImplicitConcentration
    {
        GridView grid;
        Variable C, T, rhs;
        FaceField flux;
        SparseMatrix AC;
        double tau, gamma, psi;

        SolverImplicitConcentration(const Configuration& c, const Arrays& h,
            double* concentration, double Sc, double psi_)
            : grid(c.grid.nx, c.grid.ny, c.grid.hx, c.grid.hy),
              C(grid, concentration), T(grid, h.T), rhs(grid, h.rhs), flux(grid),
              tau(c.tau), gamma(1.0 / Sc), psi(psi_)
        {}

        void form_matrix()
        {
            form_matrix_with_2d_laplace_FV(AC, grid, C, gamma, tau);
        }

        SolverImplicitConcentration(const SolverImplicitConcentration&) = delete;
        SolverImplicitConcentration& operator=(const SolverImplicitConcentration&) = delete;

        ~SolverImplicitConcentration()
        {
            delete[] flux.x;
            delete[] flux.y;
        }

        double soret_rhs(unsigned int l) const
        {
            // Для соседей AC[l,q] = -S/(Sc*d). Разность температур обнуляет
            // диагональный вклад, включая V/tau. Непроницаемые грани в сумму не входят.
            double sum = 0.0;
            for (int k = AC.row[l]; k < AC.row[l + 1]; ++k)
                sum += AC.val[k] * (T[AC.col[k]] - T[l]);
            return psi * sum;
        }

        void form_rhs(const FaceField* face_advection = nullptr)
        {
            if (face_advection)
                compute_fluxes(grid, C, *face_advection, 0.0, flux);

            const double scale = grid.dV / tau;
            for (unsigned int j = 0; j < grid.ny; ++j)
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const auto l = grid.cell(i, j);
                    rhs[l] = scale * C[l];

                    if (face_advection)
                        rhs[l] -= flux_balance(grid, flux, i, j);

                    rhs[l] += soret_rhs(l);
                }
        }

        void step(const FaceField* face_advection = nullptr)
        {
            form_rhs(face_advection);

            // При больших Sc невязка от термодиффузии может быть меньше 1e-6.
            solver_SOR(C, rhs, grid.N, AC, 1.0, nullptr, 1e-12);
        }
    };
}
