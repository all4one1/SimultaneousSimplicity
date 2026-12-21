#pragma once

#include "../fv_cpu_operators.h"
#include "../fv_matrix.h"
#include "../../iterative_solvers.h"

namespace fv_cpu
{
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
