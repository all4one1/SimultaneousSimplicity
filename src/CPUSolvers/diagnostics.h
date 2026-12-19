#pragma once

#include <cmath>
#include <deque>
#include <cmath>
#include <vector>
#include "../FromOuterSparse/SparseMatrix.h"

inline double residual_norm(double* f, const double* rhs, int NN, SparseMatrix& a)
{
    double norm = 0;
    for (int j = 0; j < NN; ++j)
    {
        const double r = rhs[j] - a.line(j, f);
        norm += r * r;
    }
    return std::sqrt(norm);
}

class RhoEstimator
{
    std::vector<double> r;

public:
    void add(double residual_norm)
    {
        r.push_back(residual_norm);
    }

    int size() const
    {
        return static_cast<int>(r.size());
    }

    int iteration_number() const
    {
        return r.empty() ? 0 : size() - 1;
    }

    double get_last()
    {
        return r.back();
    }

    // Оценка через отношение невязок за m итераций.
    double ratio(int m) const
    {
        const int k = size() - 1;

        return std::pow(r[k] / r[k - m], 1.0 / m);
    }

    // Оценка через наклон прямой для логарифмов невязок.
    double log_fit(int window) const
    {
        const int offset = size() - window;

        double y_mean = 0.0;
        for (int i = 0; i < window; ++i)
            y_mean += std::log(r[offset + i]);
        y_mean /= window;

        const double x_mean = 0.5 * (window - 1);

        double numerator = 0.0;
        double denominator = 0.0;

        for (int i = 0; i < window; ++i)
        {
            const double dx = i - x_mean;
            const double dy = std::log(r[offset + i]) - y_mean;

            numerator += dx * dy;
            denominator += dx * dx;
        }

        return std::exp(numerator / denominator);
    }

    void reset()
    {
        r.clear();
    }
};
