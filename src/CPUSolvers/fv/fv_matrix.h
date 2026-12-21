#pragma once

#include <limits>
#include <map>
#include <stdexcept>
#include "../../FromOuterSparse/SparseMatrix.h"
#include "fv_types.h"

namespace fv_cpu
{
    // Матрица для (V / tau) * phi - coef * V * laplace(phi).
    // Значения ГУ Дирихле и Неймана учитываются в правой части, не в матрице.
    inline void form_matrix_with_2d_laplace_FV(SparseMatrix& M, const GridView& g,
        const Variable& phi, double coef = 1.0, double tau = std::numeric_limits<double>::infinity())
    {
        bool periodic_x = phi.west.type == MathBoundary::periodic;
        bool periodic_y = phi.south.type == MathBoundary::periodic;
        if (periodic_x != (phi.east.type == MathBoundary::periodic)
            || periodic_y != (phi.north.type == MathBoundary::periodic))
            throw std::invalid_argument("Periodic boundaries must be paired");

        // SparseMatrix использует int для размеров и индексов.
        const unsigned int max_size = static_cast<unsigned int>((std::numeric_limits<int>::max)());
        if (g.ny != 0 && g.nx > max_size / g.ny)
            throw std::length_error("Grid size exceeds SparseMatrix index range");

        M.resize(static_cast<int>(g.nx * g.ny));

        double ax = coef * g.hy / g.hx;
        double ay = coef * g.hx / g.hy;
        double at = g.volume() / tau;

        for (unsigned int j = 0; j < g.ny; ++j)
        {
            for (unsigned int i = 0; i < g.nx; ++i)
            {
                unsigned int l = g.cell(i, j);
                std::map<int, double> m;

                auto flux = [&](unsigned int neighbor, double a, bool border, const Boundary& bc)
                {
                    if (!border || bc.type == MathBoundary::periodic)
                    {
                        m[static_cast<int>(l)] += a;
                        // Несколько граней могут связывать одну пару ячеек.
                        m[static_cast<int>(neighbor)] -= a;
                    }
                    else if (bc.type == MathBoundary::Dirichlet)
                        m[static_cast<int>(l)] += 2.0 * a;
                    else if (bc.type != MathBoundary::Neumann && bc.type != MathBoundary::NoFlux)
                        throw std::invalid_argument("Expected Dirichlet, Neumann, NoFlux or periodic boundary");
                };

                flux(g.cell(i == 0 ? g.nx - 1 : i - 1, j), ax,
                    i == 0, phi.west);
                flux(g.cell(i == g.nx - 1 ? 0 : i + 1, j), ax,
                    i == g.nx - 1, phi.east);
                flux(g.cell(i, j == 0 ? g.ny - 1 : j - 1), ay,
                    j == 0, phi.south);
                flux(g.cell(i, j == g.ny - 1 ? 0 : j + 1), ay,
                    j == g.ny - 1, phi.north);

                m[static_cast<int>(l)] += at;
                M.add_line_with_map(m, static_cast<int>(l));
            }
        }
    }
}
