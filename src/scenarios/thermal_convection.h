#pragma once

#include "../CPUSolvers/fv/fv_heat_mass_transfer/fv_heat.h"
#include "../CPUSolvers/fv/fv_projection/fv_cpu_projection.h"
#include "../CPUSolvers/fv/fv_projection/fv_output.h"

namespace scenarios
{
    inline void set_boundaries(const Configuration& config, const RUN_STATE& run,
        fv_cpu::Variable& vx, fv_cpu::Variable& vy, fv_cpu::Variable& poisson,
        fv_cpu::Variable& T)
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

        if (run.scenario == "ThermalConvectionFixed")
        {
            T.south = { MathBoundary::Dirichlet, 1.0 };
            T.north = { MathBoundary::Dirichlet, 0.0 };
        }
        else if (run.scenario == "ThermalConvectionFlux")
            T.south = T.north = { MathBoundary::Neumann, -1.0 };
        else
            throw std::invalid_argument("Unknown scenario: " + run.scenario);
    }

    inline void set_boundaries(const Configuration& config, const RUN_STATE& run,
        fv_cpu::Projection& flow, fv_cpu::Variable& T)
    {
        auto& p = flow.p;
        p.west = p.east = p.south = p.north = { MathBoundary::LinearExtrapolation };
        if (config.xbc == periodic)
            p.west = p.east = { MathBoundary::periodic };

        set_boundaries(config, run, flow.vx, flow.vy, flow.phi, T);
    }

    inline void form_buoyancy(const Physics& physics, const fv_cpu::Variable& T, double* force_y)
    {
        const double buoyancy = physics.Ra / physics.Pr;
        for (unsigned int l = 0; l < T.size; ++l)
            force_y[l] = buoyancy * T[l];
    }

    struct ThermalConvectionExplicit
    {
        const Configuration& config;
        const Arrays& fields;
        RUN_STATE& run;
        fv_cpu::SolverExplicitProjection flow;
        fv_cpu::SolverExplicitHeat heat;
        fv_cpu::RunOutput output;

        ThermalConvectionExplicit(const Configuration& c, const Arrays& h, RUN_STATE& run_,
            std::ostream& final, std::ostream& temporal, FuncTimer& timer)
            : config(c), fields(h), run(run_), flow(c, h), heat(c, h),
              output(final, temporal, timer, run_)
        {
            set_boundaries(config, run, flow.vx, flow.vy, flow.p, heat.T);
            flow.form_matrices();
        }

        void operator()()
        {
            if (run.full_reset == 1 && run.iter == 1)
                flow.reset();

            double* force_y = fields.buffer;
            form_buoyancy(config.physics, heat.T, force_y);

            heat.step(flow.face_advection);
            flow.step(nullptr, force_y);

            output.after_step(config, fields, heat.T);
        }
    };

    struct ThermalConvectionImplicit
    {
        const Configuration& config;
        const Arrays& fields;
        RUN_STATE& run;
        fv_cpu::SolverImplicitProjection flow;
        fv_cpu::SolverImplicitHeat heat;
        fv_cpu::RunOutput output;

        ThermalConvectionImplicit(const Configuration& c, const Arrays& h, RUN_STATE& run_,
            std::ostream& final, std::ostream& temporal, FuncTimer& timer)
            : config(c), fields(h), run(run_), flow(c, h), heat(c, h),
              output(final, temporal, timer, run_)
        {
            set_boundaries(config, run, flow, heat.T);
            flow.form_matrices();
            heat.form_matrix();
        }

        void operator()()
        {
            if (run.full_reset == 1 && run.iter == 1)
                flow.reset();

            double* force_y = fields.buffer;
            form_buoyancy(config.physics, heat.T, force_y);

            flow.step_balanced(nullptr, force_y);
            heat.step(&flow.face_advection);

            output.after_step(config, fields, heat.T);
        }
    };
}
