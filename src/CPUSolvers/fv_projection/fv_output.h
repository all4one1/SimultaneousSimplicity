#pragma once

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include "../../common/utilities.h"
#include "fv_cpu_projection.h"

namespace fv_cpu
{
    class RunOutput
    {
        std::ostream& w_final;
        std::ostream& w_temporal;
        FuncTimer& ftimer;
        RUN_STATE& run;

        static void write_fields(const std::string& folder, const std::string& name,
            const SolverImplicitProjection& solver, unsigned int first_row, unsigned int end_row)
        {
            std::ofstream out(_path(folder) + name + ".txt");
            out << "x, y, T, p, vx, vy\n" << std::setprecision(12);

            const auto& grid = solver.grid;
            for (unsigned int j = first_row; j < end_row; ++j)
            {
                for (unsigned int i = 0; i < grid.nx; ++i)
                {
                    const auto l = grid.cell(i, j);
                    out << (i + 0.5) * grid.hx << ' ' << (j + 0.5) * grid.hy
                        << ' ' << solver.T[l] << ' ' << solver.p[l]
                        << ' ' << solver.vx[l] << ' ' << solver.vy[l] << '\n';
                }
            }
        }

    public:
        RunOutput(std::ostream& w_final_, std::ostream& w_temporal_, FuncTimer& ftimer_, RUN_STATE& run_)
            : w_final(w_final_), w_temporal(w_temporal_), ftimer(ftimer_), run(run_)
        {
            // An append stream can start at position zero in a nonempty file.
            w_final.rdbuf()->pubseekoff(0, std::ios::end, std::ios::out);
            w_temporal.rdbuf()->pubseekoff(0, std::ios::end, std::ios::out);
        }

        void after_step(const SolverImplicitProjection& solver)
        {
            const bool sample = run.iter == 1 || run.every_time(solver.tau, run.timeq < 1000.0 ? 1.0 : 10.0);
            const bool final = run.stop_signal > 0;
            if (!sample && !final) return;

            const auto& grid = solver.grid;
            double max_speed2 = 0.0, sum_speed2 = 0.0, vx_max = 0.0, vy_max = 0.0;
            for (unsigned int l = 0; l < grid.N; ++l)
            {
                const double vx = solver.vx[l], vy = solver.vy[l];
                const double speed2 = vx * vx + vy * vy;
                max_speed2 = (std::max)(max_speed2, speed2);
                sum_speed2 += speed2;
                vx_max = (std::max)(vx_max, std::abs(vx));
                vy_max = (std::max)(vy_max, std::abs(vy));
            }
            const double Vmax = std::sqrt(max_speed2);
            const double Ek = 0.5 * grid.dV * sum_speed2;
            const double elapsed = ftimer.update_and_get("main");
            const auto name = _str(solver.Ra) + " " + _str(run.timeq);

            if (sample)
            {
                std::cout << "\nRa = " << solver.Ra << ", t= " << run.timeq << ", " << run.iter
                    << "\nVmax= " << Vmax << ", Ek= " << Ek << std::endl;
                if (!run.note.empty()) std::cout << "note: " << run.note << std::endl;

                if (w_temporal.tellp() == std::streampos(0))
                    w_temporal << "Ra, t, time(sec), calc(sec), Vmax, Ek, Vxmax, Vymax\n";
                w_temporal << solver.Ra << ' ' << run.timeq << ' ' << elapsed << ' ' << ftimer.get("calc")
                    << ' ' << Vmax << ' ' << Ek << ' ' << vx_max << ' ' << vy_max << std::endl;

                if ((run.timeq < 1000.0 && run.every_time(solver.tau, 20.0))
                    || (run.timeq >= 1000.0 && run.every_time(solver.tau, 100.0)))
                {
                    write_fields("output/fields", name, solver, 0, grid.ny);
                    const auto row = grid.ny / 2;
                    write_fields("output/lines", name, solver, row, row + 1);
                }
            }

            if (final)
            {
                if (w_final.tellp() == std::streampos(0))
                    w_final << "Ra, Vmax, Ek, Vxmax, Vymax, time(sec), t\n";
                w_final << solver.Ra << ' ' << Vmax << ' ' << Ek << ' ' << vx_max << ' ' << vy_max
                    << ' ' << elapsed << ' ' << run.timeq << std::endl;
                write_fields("output/final", name, solver, 0, grid.ny);
            }
        }
    };
}
