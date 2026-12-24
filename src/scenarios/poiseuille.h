#pragma once

#include "../common/utilities.h"
#include "../CPUSolvers/fv/fv_projection/fv_cpu_projection.h"

namespace scenarios
{
    inline void set_inlet_outlet(fv_cpu::SolverExplicitProjection& flow, double p_in, double p_out)
    {
        if (p_in <= p_out)
            throw std::invalid_argument("Poiseuille requires p_in > p_out");

        flow.p.west = { MathBoundary::Dirichlet, p_in };
        flow.p.east = { MathBoundary::Dirichlet, p_out };
        flow.vx.west = flow.vx.east = { MathBoundary::Neumann, 0.0 };
        flow.vy.west = flow.vy.east = { MathBoundary::Dirichlet, 0.0 };
    }

    struct PoiseuilleExplicit
    {
        Configuration& config;
        RUN_STATE& run;
        fv_cpu::SolverExplicitProjection flow;
        std::ostream& w_final;
        std::ostream& w_temporal;

        PoiseuilleExplicit(Configuration& c, const Arrays& h, RUN_STATE& run_,
            std::ostream& final, std::ostream& temporal, FuncTimer&)
            : config(c), run(run_), flow(c, h), w_final(final), w_temporal(temporal)
        {
            set_inlet_outlet(flow, c.physics.p_in, c.physics.p_out);
            flow.p.south = flow.p.north = { MathBoundary::Neumann, 0.0 };
            flow.vx.south = flow.vx.north = { MathBoundary::Dirichlet, 0.0 };
            flow.vy.south = flow.vy.north = { MathBoundary::Dirichlet, 0.0 };
            flow.form_matrices();

            for (auto out : { &w_final, &w_temporal })
                *out << "t, p_in, p_out, Vxmax, Vymax, Q_in, Q_out, Vx_axis, Vx_axis_exact, error_axis_pct\n"
                     << std::setprecision(12);
        }

        void operator()()
        {
            if (run.full_reset == 1 && run.iter == 1)
                flow.reset();

            flow.step();
            after_step();
        }

        double analytical_vx(double y) const
        {
            const auto& p = config.physics;
            const auto& g = config.grid;
            return p.Re * (p.p_in - p.p_out) / (2.0 * g.Lx) * y * (g.Ly - y);
        }

        // Сечение x = Lx/2 проходит через центр ячейки или между двумя столбцами.
        double mid_section(const fv_cpu::Variable& v, unsigned int j) const
        {
            const auto& g = flow.grid;
            return fv_cpu::interpolate(v[g.cell((g.nx - 1) / 2, j)], v[g.cell(g.nx / 2, j)]);
        }

        double axis_vx() const
        {
            const auto ny = flow.grid.ny;
            const auto j = ny / 2;
            if (ny % 2 == 1) return mid_section(flow.vx, j);

            // Параболическая интерполяция по парам на расстоянии hy/2 и 3hy/2 от оси.
            const double inner = 0.5 * (mid_section(flow.vx, j - 1) + mid_section(flow.vx, j));
            if (ny == 2) return 4.0 * inner / 3.0; // Используем нулевую скорость на стенках.
            const double outer = 0.5 * (mid_section(flow.vx, j - 2) + mid_section(flow.vx, j + 1));
            return (9.0 * inner - outer) / 8.0;
        }

        void write_velocity_profile() const
        {
            const auto ny = flow.grid.ny;
            std::vector<double> vx(ny), vy(ny), exact(ny), error(ny);
            for (unsigned int j = 0; j < ny; ++j)
            {
                vx[j] = mid_section(flow.vx, j);
                vy[j] = mid_section(flow.vy, j);
                exact[j] = analytical_vx(config.grid.y(j));
                error[j] = std::abs(vx[j] - exact[j]);
            }
            write_y_line(0, _path("output/lines"), "Poiseuille " + _str(run.timeq, 12), config,
                { vx.data(), vy.data(), exact.data(), error.data() }, "vx, vy, vx_exact, abs_error_vx", 1);
        }

        void after_step()
        {
            if (run.iter != 1 && !run.every_time(config.tau, 1.0) && run.stop_signal <= 0) return;

            const auto& g = flow.grid;
            double Q_in = 0.0, Q_out = 0.0;
            for (unsigned int j = 0; j < g.ny; ++j)
            {
                Q_in += g.Sx * flow.face_advection.x[g.xface(0, j)];
                Q_out += g.Sx * flow.face_advection.x[g.xface(g.nx, j)];
            }
            StatValues stat{};
            velocity_stats(config, flow.vx, flow.vy, stat);
            const double axis = axis_vx();
            const double exact = analytical_vx(0.5 * config.grid.Ly);
            const double error_pct = 100.0 * std::abs(axis - exact) / exact;
            const auto write = [&](std::ostream& out)
            {
                out << run.timeq << ' ' << config.physics.p_in << ' ' << config.physics.p_out
                    << ' ' << stat.Vx << ' ' << stat.Vy << ' ' << Q_in << ' ' << Q_out
                    << ' ' << axis << ' ' << exact << ' ' << error_pct << std::endl;
            };
            write(w_temporal);
            write_velocity_profile();
            std::cout << "t = " << run.timeq << ", Vxmax = " << stat.Vx
                << ", Vx_axis = " << axis << ", Vx_axis_exact = " << exact << ", error = " << error_pct << "%"
                << ", Q_in = " << Q_in << ", Q_out = " << Q_out << std::endl;

            if (run.stop_signal > 0)
            {
                write(w_final);
                write_fields2d(_path("output/final"), "Poiseuille " + _str(run.timeq), config,
                    { flow.p.f, flow.vx.f, flow.vy.f }, "p, vx, vy");
            }
        }
    };
}
