#pragma once
#include <utility>
#include "fv_cpu_operators.h"
#include "fv_matrix.h"
#include "../iterative_solvers.h"

namespace fv_cpu
{
    // d(phi)/dt + div(u * phi) = gamma * laplace(phi) + source.
    // gamma и source пока постоянные. Схема явная: dt выбирается по устойчивости.
    // phi и phi_new — разные буферы на одной сетке; ГУ читаются только из phi.
    //inline void step_scalar(const GridView& g, const Variable& phi, Variable& phi_new,
    //    const FaceField& face_advection, FaceField& flux, double gamma, double dt,
    //    double source = 0.0)
    //{
    //    compute_fluxes(g, phi, face_advection, gamma, flux);

    //    for (unsigned int j = 0; j < g.ny; ++j)
    //        for (unsigned int i = 0; i < g.nx; ++i)
    //        {
    //            unsigned int l = g.cell(i, j);
    //            phi_new[l] = phi[l] + dt * (source - divergence(g, flux, i, j));
    //        }
    //}

    /* Пример: диффузия температуры, неподвижная жидкость.
        const unsigned int nx = 32, ny = 32;
        double t[nx * ny]{}, t_new[nx * ny]{};
        double vx[(nx + 1) * ny]{}, vy[nx * (ny + 1)]{};
        double fx[(nx + 1) * ny]{}, fy[nx * (ny + 1)]{};

        fv_cpu::GridView grid(nx, ny, 1.0 / nx, 1.0 / ny);
        fv_cpu::Variable T(grid, t), T_new(grid, t_new);
        fv_cpu::FaceField face_advection(grid, vx, vy), flux(grid, fx, fy);
        T.west = { MathBoundary::Dirichlet, 1.0 };
        T.east = { MathBoundary::Dirichlet, 0.0 };
        // south и north по умолчанию: Нейман 0.

        fv_cpu::step_scalar(grid, T, T_new, face_advection, flux, 0.01, 0.0001);
        std::swap(T.f, T_new.f); // Меняем буферы, граничные условия остаются у T.
    */

}