#pragma once

#include "../CPUSolvers/fv/fv_heat_mass_transfer/fv_heat.h"
#include "../CPUSolvers/fv/fv_projection/fv_cpu_projection.h"
#include "../CPUSolvers/fv/fv_projection/fv_output.h"

namespace scenarios
{
    struct ThermalConvection
    {
        const Configuration& config;
        const Arrays& fields;
        RUN_STATE& run;
        fv_cpu::SolverImplicitProjection flow;
        fv_cpu::SolverImplicitHeat heat;
        fv_cpu::RunOutput output;

        ThermalConvection(const Configuration& c, const Arrays& h, RUN_STATE& run_,
            std::ostream& final, std::ostream& temporal, FuncTimer& timer)
            : config(c), fields(h), run(run_), flow(c, h), heat(c, h),
              output(final, temporal, timer, run_)
        {
            auto& p = flow.p;
            auto& phi = flow.phi;
            auto& vx = flow.vx;
            auto& vy = flow.vy;
            p.west = p.east = p.south = p.north = { MathBoundary::LinearExtrapolation };
            phi.west = phi.east = phi.south = phi.north = { MathBoundary::Neumann, 0.0 };
            vx.west = vx.east = vx.south = vx.north = { MathBoundary::Dirichlet, 0.0 };
            vy.west = vy.east = vy.south = vy.north = { MathBoundary::Dirichlet, 0.0 };

            auto& T = heat.T;
            if (c.xbc == periodic)
            {
                p.west = p.east = { MathBoundary::periodic };
                phi.west = phi.east = { MathBoundary::periodic };
                vx.west = vx.east = { MathBoundary::periodic };
                vy.west = vy.east = { MathBoundary::periodic };
                T.west = T.east = { MathBoundary::periodic };
            }
            else
                T.west = T.east = { MathBoundary::Neumann, 0.0 };

            if (run.scenario == "ThermalConvectionFixed")
            {
                T.south = { MathBoundary::Dirichlet, 1.0 };
                T.north = { MathBoundary::Dirichlet, 0.0 };
            }
            else if (run.scenario == "ThermalConvectionFlux")
            {
                T.south = { MathBoundary::Neumann, -1.0 };
                T.north = { MathBoundary::Neumann, -1.0 };
            }
            else
                throw std::invalid_argument("Unknown scenario: " + run.scenario);

            flow.form_matrices();
            heat.form_matrix();
        }

        void operator()()
        {
            // При смене Ra без полного сброса сохраняем и скорости на гранях.
            if (run.full_reset == 1 && run.iter == 1)
                flow.reset();

            double* force_y = fields.buffer;
            const double buoyancy = config.physics.Ra / config.physics.Pr;
            for (unsigned int l = 0; l < heat.grid.N; ++l)
                force_y[l] = buoyancy * heat.T[l];

            flow.step_balanced(nullptr, force_y);
            heat.step(&flow.face_advection);
            output.after_step(config, fields, heat.T);
        }
    };
}
