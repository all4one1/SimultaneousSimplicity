#pragma once

#include "../CPUSolvers/fv/fv_heat_mass_transfer/fv_heat.h"
#include "../CPUSolvers/fv/fv_projection/fv_cpu_projection.h"
#include "../CPUSolvers/fv/fv_projection/fv_output.h"
#include "../CPUSolvers/fv/fv_heat_mass_transfer/fv_concentration.h"

namespace scenarios
{
    struct ThermosolutalConvection
    {
        const Configuration& config;
        const Arrays& fields;
        RUN_STATE& run;
        fv_cpu::SolverImplicitProjection flow;
        fv_cpu::SolverImplicitHeat heat;
        fv_cpu::SolverImplicitConcentration concentration, concentration2;
        fv_cpu::RunOutput output;

        ThermosolutalConvection(const Configuration& c, const Arrays& h, RUN_STATE& run_,
            std::ostream& final, std::ostream& temporal, FuncTimer& timer)
            : config(c), fields(h), run(run_), flow(c, h), heat(c, h),
              concentration(c, h, h.C, c.physics.Sc, c.physics.psi),
              concentration2(c, h, h.C2, c.physics.Sc2, c.physics.psi2),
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

            if (run.scenario == "ThermosolutalConvectionFixed")
            {
                T.south = { MathBoundary::Dirichlet, 1.0 };
                T.north = { MathBoundary::Dirichlet, 0.0 };
            }
            else if (run.scenario == "ThermosolutalConvectionFlux")
            {
                T.south = { MathBoundary::Neumann, -1.0 };
                T.north = { MathBoundary::Neumann, -1.0 };
            }
            else
                throw std::invalid_argument("Unknown scenario: " + run.scenario);

            // На стенках суммарный поток обычной диффузии и термодиффузии равен нулю.
            for (auto* C : { &concentration.C, &concentration2.C })
            {
                C->west = C->east = C->south = C->north = { MathBoundary::NoFlux };
                if (c.xbc == periodic)
                    C->west = C->east = { MathBoundary::periodic };
            }

            flow.form_matrices();
            heat.form_matrix();
            concentration.form_matrix();
            concentration2.form_matrix();
            output.write_concentrations = true;
        }

        void operator()()
        {
            if (run.full_reset == 1 && run.iter == 1)
                flow.reset();

            double* force_y = fields.buffer;
            const double buoyancy = config.physics.Ra / config.physics.Pr;
            for (unsigned int l = 0; l < heat.grid.N; ++l)
                force_y[l] = buoyancy * (heat.T[l] + fields.C[l] + fields.C2[l]);

            flow.step_balanced(nullptr, force_y);
            heat.step(&flow.face_advection);
            concentration.step(&flow.face_advection);
            concentration2.step(&flow.face_advection);
            output.after_step(config, fields, heat.T);
        }
    };
}
