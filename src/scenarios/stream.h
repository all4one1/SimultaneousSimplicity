#pragma once

#include "../common/utilities.h"
#include "../CPUSolvers/stream/cpu_stream.h"
#include "../CPUSolvers/stream/cpu_stream_impl.h"
#include "../CPUSolvers/stream/output.h"

namespace scenarios
{
    struct ExplicitStream
    {
        Configuration& config;
        Arrays& fields;
        stream_cpu::ExplicitStream solver;
        stream_cpu::RunOutput output;

        ExplicitStream(Configuration& c, Arrays& h, RUN_STATE& run,
            std::ostream& final, std::ostream& temporal, FuncTimer& timer, Backup& backup)
            : config(c), fields(h), output(final, temporal, backup, timer, run)
        {}

        void operator()()
        {
            solver.step(fields);
            output.after_step(config, fields);
        }
    };

    struct ImplicitStream
    {
        Configuration& config;
        Arrays& fields;
        stream_cpu::ImplicitStream solver;
        stream_cpu::RunOutput output;

        ImplicitStream(Configuration& c, Arrays& h, RUN_STATE& run,
            std::ostream& final, std::ostream& temporal, FuncTimer& timer, Backup& backup)
            : config(c), fields(h), solver(c.grid.N, c), output(final, temporal, backup, timer, run)
        {}

        void operator()()
        {
            solver.step(config, fields);
            output.after_step(config, fields);
        }
    };
}
