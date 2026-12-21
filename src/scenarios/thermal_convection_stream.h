#pragma once

#include "../CPUSolvers/fv/fv_heat_mass_transfer/fv_heat.h"
#include "../CPUSolvers/fv/fv_stream.h"
#include "../CPUSolvers/fv/fv_projection/fv_output.h"

namespace scenarios
{
    struct ThermalConvectionStream
    {
        const Configuration& config;
        const Arrays& fields;
        RUN_STATE& run;
        fv_cpu::SolverExplicitStream flow;
        fv_cpu::SolverExplicitHeat heat;
        fv_cpu::RunOutput output;

        ThermalConvectionStream(const Configuration& c, const Arrays& h, RUN_STATE& run_,
            std::ostream& final, std::ostream& temporal, FuncTimer& timer)
            : config(c), fields(h), run(run_), flow(c, h), heat(c, h),
              output(final, temporal, timer, run_)
        {
            auto& ksi = flow.ksi;
            auto& omega = flow.omega;
            auto& T = heat.T;
            ksi.south = ksi.north = { MathBoundary::Dirichlet, 0.0 };
            omega.south = { MathBoundary::Dirichlet, 0.0, flow.south.data(), c.grid.nx };
            omega.north = { MathBoundary::Dirichlet, 0.0, flow.north.data(), c.grid.nx };

            if (c.xbc == periodic)
            {
                ksi.west = ksi.east = { MathBoundary::periodic };
                omega.west = omega.east = { MathBoundary::periodic };
                T.west = T.east = { MathBoundary::periodic };
            }
            else
            {
                ksi.west = ksi.east = { MathBoundary::Dirichlet, 0.0 };
                omega.west = { MathBoundary::Dirichlet, 0.0, flow.west.data(), c.grid.ny };
                omega.east = { MathBoundary::Dirichlet, 0.0, flow.east.data(), c.grid.ny };
                T.west = T.east = { MathBoundary::Neumann, 0.0 };
            }

            if (run.scenario == "ThermalConvectionFixed")
            {
                T.south = { MathBoundary::Dirichlet, 1.0 };
                T.north = { MathBoundary::Dirichlet, 0.0 };
            }
            else if (run.scenario == "ThermalConvectionFlux")
                T.south = T.north = { MathBoundary::Neumann, -1.0 };
            else
                throw std::invalid_argument("Unknown scenario: " + run.scenario);

            flow.form_matrix();
            output.write_vorticity = true;
        }

        void operator()()
        {
            if (run.iter == 1)
                flow.update_velocity();

            // Оба явных шага используют температуру и скорость предыдущего слоя.
            double* force_y = fields.buffer;
            const double buoyancy = config.physics.Ra / config.physics.Pr;
            for (unsigned int l = 0; l < heat.grid.N; ++l)
                force_y[l] = buoyancy * heat.T[l];

            heat.step(flow.velocity);
            flow.step(nullptr, force_y);
            output.after_step(config, fields, heat.T);
        }
    };
}
