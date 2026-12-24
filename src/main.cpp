#include <cmath>
#include <fstream>
#include <iostream>

#include "common/utilities.h"
#include "common/types.h"
#include "common/init.h"
#include "scenarios/poiseuille.h"
#include "scenarios/thermal_convection.h"
#include "scenarios/thermal_convection_stream.h"
#include "scenarios/thermosolutal_convection.h"

Configuration host{};
RUN_STATE run;

int main()
{
	//init_parameters(host, run, "parameters.txt");
	init_parameters(host, run, "parameters_poiseuille.txt");

	Arrays hostptr{};
	FuncTimer ftimer;
	
	hostptr.N = host.grid.N;
	allocate_host_arrays({ 
		&hostptr.T, &hostptr.T0, 
		&hostptr.C, &hostptr.C0, 
		&hostptr.C2, &hostptr.C20,
		&hostptr.omega, &hostptr.omega0, &hostptr.ksi, &hostptr.ksi0, 
		&hostptr.buffer, &hostptr.buffer2, &hostptr.rhs,
		&hostptr.p, &hostptr.vx, &hostptr.vy },
		host.grid.N);
	

	Backup backup;
	std::ofstream w_final, w_temporal;
	init_run(backup, run, host, hostptr, w_final, w_temporal);

	scenarios::PoiseuilleExplicit scenario(host, hostptr, run, w_final, w_temporal, ftimer);
	//scenarios::ThermalConvectionStream scenario(host, hostptr, run, w_final, w_temporal, ftimer);
	//scenarios::ThermalConvectionExplicit scenario(host, hostptr, run, w_final, w_temporal, ftimer);
	//scenarios::ThermalConvectionImplicit scenario(host, hostptr, run, w_final, w_temporal, ftimer);
	//scenarios::ThermosolutalConvectionExplicit scenario(host, hostptr, run, w_final, w_temporal, ftimer);
	//scenarios::ThermosolutalConvectionImplicit scenario(host, hostptr, run, w_final, w_temporal, ftimer);

reset:
	if (run.call_i >= run.call_max)				return 0;
	if (run.call_i > 0 && run.iter == 0)		host.physics.Ra += run.incr_parameter;
	if (run.full_reset == 1 && run.iter == 0)	init_fields(host, hostptr);

	ftimer.start("main");

	while (run.stop_signal == 0)
	{
		run.check_stop_by_click(1, 's');
		run.check_stop_by_click(-1, 'q');

		run.iter++;
		run.timeq += host.tau;
		if (run.timeq > run.timeq_limit) run.stop_signal = 1;
		
		ftimer.start("calc");
		scenario();
		ftimer.end("calc");

		if (run.stop_signal == 1)
		{
			run.reset();
			++run.call_i;
			goto reset;
		}
	} ftimer.end("main");

	std::cout << "run.stop: " << run.stop_signal << std::endl;
	
	return 0;
}
