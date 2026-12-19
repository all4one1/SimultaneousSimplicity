#pragma once

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include "../../../common/utilities.h"
#include "../fv_cpu_operators.h"

namespace fv_cpu
{
    class RunOutput
    {
        std::ostream& w_final;
        std::ostream& w_temporal;
        FuncTimer& ftimer;
        RUN_STATE& run;
        StatValues previous{};
        bool has_previous = false;
        unsigned int steady_count = 0;

        static StatValues collect_statistics(const Configuration& c, const Arrays& fields, const Variable& T)
        {
            StatValues stat{};
            velocity_stats(c, fields.vx, fields.vy, stat);

            const auto& grid = c.grid;
            const auto top = (grid.ny - 1) * grid.offset;
            const double distance = 0.5 * grid.hy;
            double delta_T = 0.0;
            if (T.south.type == MathBoundary::Neumann)
            {
                // При заданном потоке восстанавливаем средний перепад температур между стенками.
                for (unsigned int i = 0; i < grid.nx; ++i)
                    delta_T += boundary_value(T.south, i, T[i], -distance)
                             - boundary_value(T.north, i, T[top + i], distance);
                delta_T /= grid.nx;
                stat.NuDown = -grid.Ly * T.south.value / delta_T;
                stat.NuTop = -grid.Ly * T.north.value / delta_T;
            }
            else
            {
                delta_T = T.south.value - T.north.value;
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    stat.NuDown += T.south.value - T[i];
                    stat.NuTop += T[top + i] - T.north.value;
                }
                const double scale = grid.Ly / (distance * grid.nx * delta_T);
                stat.NuDown *= scale;
                stat.NuTop *= scale;
            }
            stat.Nu = 0.5 * (stat.NuDown + stat.NuTop);

            // Объёмная оценка Nu по среднему конвективному потоку.
            double vyT = 0.0;
            for (unsigned int l = 0; l < grid.N; ++l)
                vyT += fields.vy[l] * fields.T[l];
            stat.Nu2 = 1.0 + c.physics.Pr * grid.Ly * vyT / (grid.N * delta_T);
            return stat;
        }

        void check_convergence(const StatValues& stat)
        {
            constexpr double tolerance = 1e-5;
            constexpr unsigned int required = 20;
            if (!has_previous || run.iter == 1)
            {
                previous = stat;
                has_previous = true;
                steady_count = 0;
                std::cout << "Steady: first sample, count = 0/" << required << std::endl;
                return;
            }

            bool steady = true;
            double largest = 0.0;
            const char* limiting = nullptr;
            const auto change = [&](const char* name, double value, double last)
            {
                const double diff = std::abs(value - last);
                steady = steady && diff <= tolerance * std::abs(last);
                const double relative = last != 0.0 ? diff / std::abs(last)
                    : (diff == 0.0 ? 0.0 : std::numeric_limits<double>::infinity());
                if (relative > largest || std::isnan(relative))
                {
                    largest = relative;
                    limiting = name;
                }
                return relative;
            };
            const double dVmax = change("Vmax", stat.Vmax, previous.Vmax);
            const double dEk = change("Ek", stat.Ek, previous.Ek);
            const double dNu = change("Nu", stat.Nu, previous.Nu);
            steady_count = steady ? steady_count + 1 : 0;
            previous = stat;

            std::ostringstream report;
            report << std::scientific << std::setprecision(2)
                << "dVmax = " << dVmax << ", dEk = " << dEk
                << ", dNu = " << dNu << "\nSteady: ";
            if (std::isfinite(largest))
                report << std::defaultfloat << std::setprecision(3) << largest / tolerance << "x tolerance";
            else
                report << "relative change undefined";
            if (limiting) report << " (" << limiting << ')';
            report << ", count = " << steady_count << '/' << required;
            std::cout << report.str() << std::endl;

            if (steady_count >= required && run.timeq >= run.timeq_minimal && run.stop_signal == 0)
                run.stop_signal = 1;
        }

        void write_fields(const std::string& folder, const std::string& name,
            const Grid& grid, const Arrays& fields, unsigned int first_row, unsigned int end_row) const
        {
            std::ofstream out(_path(folder) + name + ".txt");
            out << (write_vorticity ? "x, y, T, ksi, omega, vx, vy\n" : "x, y, T, p, vx, vy\n")
                << std::setprecision(12);

            for (unsigned int j = first_row; j < end_row; ++j)
            {
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const auto l = i + grid.offset * j;
                    out << grid.x(i) << ' ' << grid.y(j) << ' ' << fields.T[l];
                    if (write_vorticity) out << ' ' << fields.ksi[l] << ' ' << fields.omega[l];
                    else out << ' ' << fields.p[l];
                    out << ' ' << fields.vx[l] << ' ' << fields.vy[l] << '\n';
                }
            }
        }

    public:
        bool write_vorticity = false;

        RunOutput(std::ostream& w_final_, std::ostream& w_temporal_, FuncTimer& ftimer_, RUN_STATE& run_)
            : w_final(w_final_), w_temporal(w_temporal_), ftimer(ftimer_), run(run_)
        {
            // An append stream can start at position zero in a nonempty file.
            w_final.rdbuf()->pubseekoff(0, std::ios::end, std::ios::out);
            w_temporal.rdbuf()->pubseekoff(0, std::ios::end, std::ios::out);
        }

        void after_step(const Configuration& c, const Arrays& fields, const Variable& T)
        {
            const double interval = run.timeq < 1000.0 ? 1 : 10.0;
            const int steps = (std::max)(1, static_cast<int>(std::round(interval / c.tau)));
            const bool snapshot = run.every_time(c.tau, run.timeq < 1000.0 ? 10.0 : 100.0);
            const bool sample = run.iter == 1 || run.every(steps) || snapshot;
            if (!sample && run.stop_signal <= 0) return;

            const auto& grid = c.grid;
            const double Ra = c.physics.Ra;
            const auto stat = collect_statistics(c, fields, T);
            const auto point = (std::min)(10u, grid.nx - 1) + grid.offset * (std::min)(10u, grid.ny - 1);
            const double maxdif_T = max_difference(c, fields.T);
            const double elapsed = ftimer.update_and_get("main");
            const auto name = _str(Ra) + " " + _str(run.timeq);

            if (sample)
            {
                std::cout << "\nRa = " << Ra << ", t= " << run.timeq << ", " << run.iter
                    << "\nVmax= " << stat.Vmax << ", Ek= " << stat.Ek << ", Nu= " << stat.Nu << std::endl;
                check_convergence(stat);
                if (!run.note.empty()) std::cout << "note: " << run.note << std::endl;

                if (run.iter == 1)
                    w_temporal << "t, time(sec), calc(sec), Vmax, Ek, Vxmax, Vymax, "
                        "T_point, maxdif_T, Nu, NuDown, NuTop, Nu2, steady_count, Ra=" << Ra << '\n';
                w_temporal << run.timeq << ' ' << elapsed << ' ' << ftimer.get("calc")
                    << ' ' << stat.Vmax << ' ' << stat.Ek << ' ' << stat.Vx << ' ' << stat.Vy
                    << ' ' << fields.T[point] << ' ' << maxdif_T << ' ' << stat.Nu
                    << ' ' << stat.NuDown << ' ' << stat.NuTop << ' ' << stat.Nu2 << ' ' << steady_count << std::endl;

                if (snapshot)
                {
                    write_fields("output/fields", name, grid, fields, 0, grid.ny);
                    const auto row = grid.ny / 2;
                    write_fields("output/lines", name, grid, fields, row, row + 1);
                }
            }

            if (run.stop_signal > 0)
            {
                if (w_final.tellp() == std::streampos(0))
                    w_final << "Ra, Vmax, Ek, Vxmax, Vymax, time(sec), t, T_point, maxdif_T, Nu, NuDown, NuTop, Nu2\n";
                w_final << Ra << ' ' << stat.Vmax << ' ' << stat.Ek << ' ' << stat.Vx << ' ' << stat.Vy
                    << ' ' << elapsed << ' ' << run.timeq << ' ' << fields.T[point] << ' ' << maxdif_T
                    << ' ' << stat.Nu << ' ' << stat.NuDown << ' ' << stat.NuTop << ' ' << stat.Nu2 << std::endl;
                write_fields("output/final", name, grid, fields, 0, grid.ny);
            }
        }
    };
}
