#pragma once

#include <stdexcept>
#include "fv_types.h"

namespace fv_cpu
{
    inline double interpolate(double left, double right)
    {
        return 0.5 * (left + right);
    }

    inline double gradient(double left, double right, double distance)
    {
        return (right - left) / distance;
    }

    // Конвективный поток по схеме upwind. Скорость направлена от left к right.
    inline double convective_flux_upwind(double left, double right, double velocity,
        double area)
    {
        double phi_upwind = velocity >= 0.0 ? left : right;
        return area * velocity * phi_upwind;
    }


    // Диффузионный поток через грань. Скорость для него не нужна.
    inline double diffusive_flux(double left, double right, double gamma,
        double distance, double area)
    {
        return -area * gamma * gradient(left, right, distance);
    }

    // Суммарный поток через внутреннюю грань, с учётом площади.
    inline double total_face_flux(double left, double right, double velocity,
        double gamma, double distance, double area)
    {
        return convective_flux_upwind(left, right, velocity, area)
            + diffusive_flux(left, right, gamma, distance, area);
    }

    // Смещение от центра ячейки до грани отрицательно на west и south.
    inline double boundary_value(const Boundary& bc, unsigned int q,
        double cell_value, double offset)
    {
        if (bc.type == MathBoundary::Dirichlet) return bc.at(q);
        if (bc.type == MathBoundary::Neumann)
            return cell_value + offset * bc.at(q);
        throw std::invalid_argument("Expected Dirichlet or Neumann boundary");
    }

    // Интеграл компоненты градиента по ячейке: S * (phi_plus - phi_minus).
    inline double integrated_gradient(const GridView& g, const double* phi,
        unsigned int i, unsigned int j, Axis direction, const Boundary& minus, const Boundary& plus)
    {
        unsigned int coordinate, extent, stride, q;
        double distance, area;

        switch (direction)
        {
        case Axis::x:
            coordinate = i;
            extent = g.nx;
            stride = 1;
            q = j;
            distance = g.hx;
            area = g.Sx;
            break;
        case Axis::y:
            coordinate = j;
            extent = g.ny;
            stride = g.nx;
            q = i;
            distance = g.hy;
            area = g.Sy;
            break;
        default:
            throw std::invalid_argument("GridView supports only x and y gradient components");
        }

        unsigned int l = g.cell(i, j);
        double phi_minus, phi_plus;
        if (coordinate > 0)
            phi_minus = interpolate(phi[l - stride], phi[l]);
        else if (minus.type == MathBoundary::periodic)
            phi_minus = interpolate(phi[l + (extent - 1) * stride], phi[l]);
        else if (minus.type == MathBoundary::LinearExtrapolation)
            phi_minus = extent > 1 ? 1.5 * phi[l] - 0.5 * phi[l + stride] : phi[l];
        else
            phi_minus = boundary_value(minus, q, phi[l], -0.5 * distance);

        if (coordinate + 1 < extent)
            phi_plus = interpolate(phi[l], phi[l + stride]);
        else if (plus.type == MathBoundary::periodic)
            phi_plus = interpolate(phi[l], phi[l - (extent - 1) * stride]);
        else if (plus.type == MathBoundary::LinearExtrapolation)
            phi_plus = extent > 1 ? 1.5 * phi[l] - 0.5 * phi[l - stride] : phi[l];
        else
            phi_plus = boundary_value(plus, q, phi[l], 0.5 * distance);

        return (phi_plus - phi_minus) * area;
    }

    inline double integrated_gradient(const GridView& g, const Variable& phi,
        unsigned int i, unsigned int j, Axis direction)
    {
        if (direction == Axis::x)
            return integrated_gradient(g, phi.f, i, j, direction, phi.west, phi.east);
        return integrated_gradient(g, phi.f, i, j, direction, phi.south, phi.north);
    }

    // Интеграл дивергенции по ячейке для скорости в центрах ячеек.
    inline double integrated_divergence(const GridView& g, const Variable& vx, const Variable& vy,
        unsigned int i, unsigned int j)
    {
        return integrated_gradient(g, vx, i, j, Axis::x)
            + integrated_gradient(g, vy, i, j, Axis::y);
    }

    // Известная добавка в правую часть при неявной диффузии с коэффициентом gamma.
    // Вклад неизвестного значения в ячейке уже включён в матрицу.
    inline void add_diffusion_boundary_rhs(double& rhs, const GridView& g, const Variable& phi,
        unsigned int i, unsigned int j, double gamma)
    {
        const auto add = [&](const Boundary& bc, unsigned int q, double distance, double area, double normal)
        {
            if (bc.type == MathBoundary::Dirichlet)
                rhs += gamma * area / distance * bc.at(q);
            else if (bc.type == MathBoundary::Neumann)
                rhs += gamma * area * normal * bc.at(q);
            else if (bc.type != MathBoundary::periodic && bc.type != MathBoundary::NoFlux)
                throw std::invalid_argument("Expected Dirichlet, Neumann, NoFlux or periodic boundary");
        };

        if (i == 0)        add(phi.west,  j, 0.5 * g.hx, g.Sx, -1.0);
        if (i + 1 == g.nx) add(phi.east,  j, 0.5 * g.hx, g.Sx,  1.0);
        if (j == 0)        add(phi.south, i, 0.5 * g.hy, g.Sy, -1.0);
        if (j + 1 == g.ny) add(phi.north, i, 0.5 * g.hy, g.Sy,  1.0);
    }

    // Поток вдоль +x или +y, как на внутренних гранях.
    inline double boundary_flux(const Boundary& bc, unsigned int q, double cell_value,
        double velocity, double gamma, double offset, double area)
    {
        if (bc.type == MathBoundary::NoFlux) return 0.0;

        const double face = boundary_value(bc, q, cell_value, offset);
        const double derivative = bc.type == MathBoundary::Neumann
            ? bc.at(q) : gradient(cell_value, face, offset);
        const double convection = offset < 0.0
            ? convective_flux_upwind(face, cell_value, velocity, area)
            : convective_flux_upwind(cell_value, face, velocity, area);
        return convection - area * gamma * derivative;
    }

    // face_advection содержит нормальные скорости переноса на гранях, без множителя площади.
    // flux содержит суммарные потоки переноса и диффузии вдоль +x и +y.
    inline void compute_fluxes(const GridView& g, const Variable& phi,
        const FaceField& face_advection, double gamma, FaceField& flux)
    {
        bool periodic_x = phi.west.type == MathBoundary::periodic;
        bool periodic_y = phi.south.type == MathBoundary::periodic;
        if (periodic_x != (phi.east.type == MathBoundary::periodic)
            || periodic_y != (phi.north.type == MathBoundary::periodic))
            throw std::invalid_argument("Periodic boundaries must be paired");

        // Вертикальные грани: площадь hy, расстояние между центрами hx.
        for (unsigned int j = 0; j < g.ny; ++j)
        {
            for (unsigned int i = 1; i < g.nx; ++i)
            {
                unsigned int face = g.xface(i, j);
                flux.x[face] = total_face_flux(phi[g.cell(i - 1, j)], phi[g.cell(i, j)],
                    face_advection.x[face], gamma, g.hx, g.hy);
            }

            unsigned int west = g.xface(0, j);
            unsigned int east = g.xface(g.nx, j);
            if (periodic_x)
            {
                // Две записи одной периодической грани. Берём скорость на west.
                flux.x[west] = total_face_flux(phi[g.cell(g.nx - 1, j)], phi[g.cell(0, j)],
                    face_advection.x[west], gamma, g.hx, g.hy);
                flux.x[east] = flux.x[west];
            }
            else
            {
                flux.x[west] = boundary_flux(phi.west, j, phi[g.cell(0, j)],
                    face_advection.x[west], gamma, -0.5 * g.hx, g.hy);
                flux.x[east] = boundary_flux(phi.east, j, phi[g.cell(g.nx - 1, j)],
                    face_advection.x[east], gamma, 0.5 * g.hx, g.hy);
            }
        }

        // Горизонтальные грани: площадь hx, расстояние между центрами hy.
        for (unsigned int i = 0; i < g.nx; ++i)
        {
            for (unsigned int j = 1; j < g.ny; ++j)
            {
                unsigned int face = g.yface(i, j);
                flux.y[face] = total_face_flux(phi[g.cell(i, j - 1)], phi[g.cell(i, j)],
                    face_advection.y[face], gamma, g.hy, g.hx);
            }

            unsigned int south = g.yface(i, 0);
            unsigned int north = g.yface(i, g.ny);
            if (periodic_y)
            {
                flux.y[south] = total_face_flux(phi[g.cell(i, g.ny - 1)], phi[g.cell(i, 0)],
                    face_advection.y[south], gamma, g.hy, g.hx);
                flux.y[north] = flux.y[south];
            }
            else
            {
                flux.y[south] = boundary_flux(phi.south, i, phi[g.cell(i, 0)],
                    face_advection.y[south], gamma, -0.5 * g.hy, g.hx);
                flux.y[north] = boundary_flux(phi.north, i, phi[g.cell(i, g.ny - 1)],
                    face_advection.y[north], gamma, 0.5 * g.hy, g.hx);
            }
        }
    }

    // Суммарный выходящий поток через грани ячейки, без деления на объём.
    inline double flux_balance(const GridView& g, const FaceField& flux,
        unsigned int i, unsigned int j)
    {
        return flux.x[g.xface(i + 1, j)] - flux.x[g.xface(i, j)]
            + flux.y[g.yface(i, j + 1)] - flux.y[g.yface(i, j)];
    }

    inline double divergence(const GridView& g, const FaceField& flux,
        unsigned int i, unsigned int j)
    {
        return flux_balance(g, flux, i, j) / g.volume();
    }
}
