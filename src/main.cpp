

#include <cmath>
#include <fstream>
#include <iostream>

#include "common/utilities.h"
#include "common/types.h"


using std::cout;
using std::endl;
Configuration host{};
#include "common/init.h"
#include "CPUSolvers/stream/cpu_stream.h"
#include "CPUSolvers/stream/cpu_stream_impl.h"
#include "CPUSolvers/stream/output.h"
#include "CPUSolvers/fv_projection/fv_output.h"




RUN_STATE run;


int main(int argc, char** argv)
{
	init_parameters(host, run, "parameters.txt");

	Arrays hostptr{};
	FuncTimer ftimer;
	StatValues stat;
	
	unsigned int &N = host.grid.N;
	hostptr.N = N;
	allocate_host_arrays({ 
		&hostptr.T, &hostptr.T0, 
		&hostptr.C, &hostptr.C0, 
		&hostptr.C2, &hostptr.C20,
		&hostptr.omega, &hostptr.omega0, &hostptr.ksi, &hostptr.ksi0, 
		&hostptr.buffer, &hostptr.buffer2, &hostptr.rhs,
		&hostptr.vx, &hostptr.vy }, 
		host.grid.N);
	

	Backup backup("recovery", true);
	std::ofstream w_final, w_temporal;
	init_run(backup, run, host, hostptr, w_final, w_temporal);

	stream_cpu::ExplicitStream explicit_stream;
	stream_cpu::ImplicitStream implicit_stream(N, host);


reset:
	if (run.call_i >= run.call_max)				return 0;
	if (run.call_i > 0 && run.iter == 0)		host.physics.Ra += run.incr_parameter;
	if (run.full_reset == 1 && run.iter == 0)	init_fields(host, hostptr);


	stream_cpu::RunOutput output(w_final, w_temporal, backup, ftimer, stat, run);
	fv_cpu::RunOutput fv_output(w_final, w_temporal, ftimer, run);



	ftimer.start("main");

	while (run.stop_signal == 0)
	{
		run.check_stop_by_click(1, 's');
		run.check_stop_by_click(-1, 'q');

		run.iter++;
		run.timeq += host.tau;
		if (run.timeq > run.timeq_limit) run.stop_signal = 1;


		ftimer.start("calc");
		
		if (run.compute_mode == SolverMode::ExplicitStream)	explicit_stream.step(hostptr);
		if (run.compute_mode == SolverMode::ImplicitStream)	implicit_stream.step(host, hostptr);
		
		output.after_step(host, hostptr);

		ftimer.end("calc");
		if (run.stop_signal == 1)
		{
			run.reset();
			++run.call_i;
			goto reset;
		}
	} ftimer.end("main");

	cout << "run.stop: " << run.stop_signal << endl;
	
	return 0;
}
