#pragma once

#include "../CPUSolvers/fv/fv_heat_mass_transfer/fv_heat.h"
#include "../CPUSolvers/fv/fv_heat_mass_transfer/fv_concentration.h"
#include "../CPUSolvers/fv/fv_projection/fv_cpu_projection.h"
#include "../CPUSolvers/fv/fv_projection/fv_output.h"

namespace scenarios
{
    inline void set_boundaries(const Configuration& config, const RUN_STATE& run,
        fv_cpu::Variable& vx, fv_cpu::Variable& vy, fv_cpu::Variable& poisson,
        fv_cpu::Variable& T, fv_cpu::Variable& C, fv_cpu::Variable& C2)
    {
        poisson.west = poisson.east = poisson.south = poisson.north = { MathBoundary::Neumann, 0.0 };
        vx.west = vx.east = vx.south = vx.north = { MathBoundary::Dirichlet, 0.0 };
        vy.west = vy.east = vy.south = vy.north = { MathBoundary::Dirichlet, 0.0 };

        if (config.xbc == periodic)
        {
            poisson.west = poisson.east = { MathBoundary::periodic };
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
            T.south = T.north = { MathBoundary::Neumann, -1.0 };
        else
            throw std::invalid_argument("Unknown scenario: " + run.scenario);

        // На стенках суммарный поток обычной диффузии и термодиффузии равен нулю.
        for (auto* component : { &C, &C2 })
        {
            component->west = component->east = component->south = component->north = { MathBoundary::NoFlux };
            if (config.xbc == periodic)
                component->west = component->east = { MathBoundary::periodic };
        }
    }

    inline void set_boundaries(const Configuration& config, const RUN_STATE& run,
        fv_cpu::Projection& flow, fv_cpu::Variable& T, fv_cpu::Variable& C, fv_cpu::Variable& C2)
    {
        auto& p = flow.p;
        p.west = p.east = p.south = p.north = { MathBoundary::LinearExtrapolation };
        if (config.xbc == periodic)
            p.west = p.east = { MathBoundary::periodic };

        set_boundaries(config, run, flow.vx, flow.vy, flow.phi, T, C, C2);
    }

    inline void form_buoyancy(const Physics& physics, const fv_cpu::Variable& T,
        const fv_cpu::Variable& C, const fv_cpu::Variable& C2, double* force_y)
    {
        const double buoyancy = physics.Ra / physics.Pr;
        for (unsigned int l = 0; l < T.size; ++l)
            force_y[l] = buoyancy * (T[l] + C[l] + C2[l]);
    }

    struct ThermosolutalConvectionExplicit
    {
        const Configuration& config;
        const Arrays& fields;
        RUN_STATE& run;
        fv_cpu::SolverExplicitProjection flow;
        fv_cpu::SolverExplicitHeat heat;
        fv_cpu::SolverExplicitConcentration concentration, concentration2;
        fv_cpu::RunOutput output;

        ThermosolutalConvectionExplicit(const Configuration& c, const Arrays& h, RUN_STATE& run_,
            std::ostream& final, std::ostream& temporal, FuncTimer& timer)
            : config(c), fields(h), run(run_), flow(c, h), heat(c, h),
              concentration(c, h, h.C, c.physics.Sc, c.physics.psi),
              concentration2(c, h, h.C2, c.physics.Sc2, c.physics.psi2),
              output(final, temporal, timer, run_)
        {
            set_boundaries(config, run, flow.vx, flow.vy, flow.p, heat.T, concentration.C, concentration2.C);
            flow.form_matrices();
            output.write_concentrations = true;
        }

        void operator()()
        {
            if (run.full_reset == 1 && run.iter == 1)
                flow.reset();

            double* force_y = fields.buffer;
            form_buoyancy(config.physics, heat.T, concentration.C, concentration2.C, force_y);

            // Для явного эффекта Соре обе концентрации используют T с начала шага.
            concentration.step(flow.face_advection);
            concentration2.step(flow.face_advection);
            heat.step(flow.face_advection);
            flow.step(nullptr, force_y);

            output.after_step(config, fields, heat.T);
        }
    };

    struct ThermosolutalConvectionImplicit
    {
        const Configuration& config;
        const Arrays& fields;
        RUN_STATE& run;
        fv_cpu::SolverImplicitProjection flow;
        fv_cpu::SolverImplicitHeat heat;
        fv_cpu::SolverImplicitConcentration concentration, concentration2;
        fv_cpu::RunOutput output;

        ThermosolutalConvectionImplicit(const Configuration& c, const Arrays& h, RUN_STATE& run_,
            std::ostream& final, std::ostream& temporal, FuncTimer& timer)
            : config(c), fields(h), run(run_), flow(c, h), heat(c, h),
              concentration(c, h, h.C, c.physics.Sc, c.physics.psi),
              concentration2(c, h, h.C2, c.physics.Sc2, c.physics.psi2),
              output(final, temporal, timer, run_)
        {
            set_boundaries(config, run, flow, heat.T, concentration.C, concentration2.C);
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
            form_buoyancy(config.physics, heat.T, concentration.C, concentration2.C, force_y);

            flow.step_balanced(nullptr, force_y);
            heat.step(&flow.face_advection);
            concentration.step(&flow.face_advection);
            concentration2.step(&flow.face_advection);

            output.after_step(config, fields, heat.T);
        }
    };
}
