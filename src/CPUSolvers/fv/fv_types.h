#pragma once

#include <cstddef>
#include "../../common/types.h"

namespace fv_cpu
{
    enum class Axis { x, y };

    // Равномерная сетка 2D. nx и ny — число ячеек, без фиктивных слоёв.
    struct GridView
    {
        unsigned int nx, ny, N;
        double hx, hy, Sx, Sy, dV;

        GridView() = default;

        GridView(unsigned int nx_, unsigned int ny_, double hx_, double hy_)
            : nx(nx_), ny(ny_), hx(hx_), hy(hy_)
        {
            dV = hx * hy;
            N = nx * ny;
            Sx = hy;
            Sy = hx;
        }

        unsigned int cell(unsigned int i, unsigned int j) const { return i + nx * j; }
        unsigned int xface(unsigned int i, unsigned int j) const { return i + (nx + 1) * j; }
        unsigned int yface(unsigned int i, unsigned int j) const { return i + nx * j; }
        double volume() const { return hx * hy; }
    };

    struct Boundary
    {
        MathBoundary type = MathBoundary::Neumann;
        // Нейман: dφ/dx на west/east, dφ/dy на south/north.
        double value = 0.0;

        // nullptr означает постоянное value. Массив выделяется снаружи.
        // west/east: ny значений; south/north: nx значений.
        const double* values = nullptr;
        unsigned int count = 0;

        double at(unsigned int q) const
        {
            return values == nullptr ? value : values[q];
        }
    };

    // Variable не освобождает массив. При копировании копируется только указатель на данные.
    struct Variable
    {
        double* f = nullptr;
        unsigned int size = 0;
        Boundary west, east, south, north;

        Variable() = default;
        Variable(const GridView& g, double* data)
            : f(data), size(g.nx * g.ny)
        {}
        Variable(const GridView& g)
            : size(g.nx* g.ny)
        {
            f = new double[size] {};
        }

        double& operator[](unsigned int l) { return f[l]; }
        const double& operator[](unsigned int l) const { return f[l]; }
        operator double* () noexcept { return f; }
        operator const double* () const noexcept { return f; }
    };

    struct FaceField
    {
        double* x = nullptr; // (nx + 1) * ny граней
        double* y = nullptr; // nx * (ny + 1) граней
        unsigned int x_size = 0, y_size = 0;

        FaceField() = default;
        FaceField(const GridView& g, double* x_data, double* y_data)
            : x(x_data), y(y_data), x_size((g.nx + 1) * g.ny), y_size(g.nx * (g.ny + 1))
        {}
        // Оба массива освобождает вызывающий код через delete[].
        explicit FaceField(const GridView& g) : FaceField(g, nullptr, nullptr)
        {
            x = new double[x_size]{};
            y = new double[y_size]{};
        }
    };
}
