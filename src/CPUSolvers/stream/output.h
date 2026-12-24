#pragma once

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>

#include "../../common/utilities.h"

namespace stream_cpu
{
	void transform_to_velocity(Configuration& c, double* ksi, double* vx, double* vy);

	inline void collect_statistics(Configuration& c, const RUN_STATE& run, Arrays& fields, StatValues& stat)
	{
		//Nu_y(c, fields.T, stat.Nu.top, stat.Nu.down, run.heatflux ? 1.0 : 0);
		//Nu_y(c, fields.C, stat.Sh_C.top, stat.Sh_C.down, run.heatflux ? 1.0 : 0);

		make_full(c, fields.buffer, fields.T, run.full_fields);
		make_full(c, fields.buffer2, fields.C, run.full_fields);
		transform_to_velocity(c, fields.ksi, fields.vx, fields.vy);
		velocity_stats(c, fields.vx, fields.vy, stat);
		Nu_y_for_fixed_flux(c, fields.buffer, stat.Nu.mean);
		Nu_y_for_fixed_flux(c, fields.buffer2, stat.Sh_C.mean);
		Nu_y_for_fixed_flux2(c, fields.buffer, fields.vy, c.physics.Pr, stat.Nu.volume);
		Nu_y_for_fixed_flux2(c, fields.buffer2, fields.vy, c.physics.Sc, stat.Sh_C.volume);

		stat.n_vortex = vortex_count((c.grid.ny_points - 1) / 2, c, fields.ksi);
		stat.ksi_max = absmax(fields.ksi, c.grid.N);
		stat.ksi_sum = sum_abs(fields.ksi, c.grid.N);
		stat.omega_sum = sum_abs(fields.omega, c.grid.N);
		stat.C_sum_signed = sum_signed(fields.C, c.grid.N);
	}

	inline void write_step_output(std::ostream& w_temporal, Backup& backup, Configuration& c,
		RUN_STATE& run, const Arrays& fields, const StatValues& stat, FuncTimer& ftimer,
		const Checker& check_ksi, const Checker& check_omega, const Checker& check_ksi_max,
		const Checker& check_Vmax, const Checker& check_Ek)
	{
		const auto& grid = c.grid;
		const auto last_x = grid.nx_points - 1;
		const auto last_y = grid.ny_points - 1;
		const auto middle_x = last_x / 2;
		const auto top_index = middle_x + grid.offset * last_y;
		const auto sample_index = (std::min)(10u, last_x) + grid.offset * (std::min)(10u, last_y);
		const auto temperature_index = (std::min)(5u, last_x) + grid.offset * (std::min)(5u, last_y);
		const double dC = fields.buffer2[top_index] - fields.buffer2[middle_x];
		// The old INDEX macro expanded the first dC1 index to top_index - 1.
		const double dC1 = fields.buffer2[top_index - 1] - fields.buffer2[middle_x + grid.offset];

		//if (run.every_time(c.tau, 0.1))
		{
			std::cout << std::endl << "Ra = " << c.physics.Ra << ", t= " << run.timeq << ", " << run.iter << std::endl;
			std::cout << "ksi= " << stat.ksi_max << ", Vmax= " << stat.Vmax << ", dC= " << dC
				<< ", Pe = " << stat.Pe << ", Csum = " << stat.C_sum_signed
				<< ", T_fix = " << fields.T[temperature_index] << std::endl;
			if (!run.note.empty()) std::cout << "note: " << run.note << std::endl;
		}

		if (run.iter == 1)
		{
			w_temporal << "t, time(sec), time(sec)v2, max_ksi, omega_sum, ksi_point, T_point, C_point, Vmax, Ek, Csum, "
				"dC, dC1, Nu, Shr, Nu2, Shr2, Vxmax, Vymax, maxdif_T, maxdif_C, ksi_incr, check_Vmax, Ek_incr, N_vortex, "
				<< "output_note, Ra=" << c.physics.Ra << std::endl;
		}
		w_temporal << run.timeq << " " << ftimer.update_and_get("main") << " " << ftimer.get("calc")
			<< " " << stat.ksi_max << " " << stat.omega_sum
			<< " " << fields.ksi[sample_index] << " " << fields.T[sample_index] << " " << fields.C[sample_index]
			<< " " << stat.Vmax << " " << stat.Ek << " " << stat.C_sum_signed
			<< " " << dC << " " << dC1
			<< " " << stat.Nu.mean << " " << stat.Sh_C.mean
			<< "  " << stat.Nu.volume << " " << stat.Sh_C.volume
			<< "  " << stat.Vx << " " << stat.Vy
			<< "  " << max_difference(c, fields.T) << " " << max_difference(c, fields.C)
			<< "  " << check_ksi_max.ln_time << " " << check_Vmax.ln_time << " " << check_Ek.ln_time
			<< " " << stat.n_vortex << " " << std::quoted(run.output_note) << std::endl;

		if (run.timeq >= run.timeq_minimal)
		{
			std::cout << "ksi check   = " << check_ksi.dif << " " << check_ksi.dif_rel << std::endl;
			std::cout << "omega check = " << check_omega.dif << " " << check_omega.dif_rel << std::endl;
		}

		if ((run.every_time(c.tau, 20.0) && run.timeq < 1000)
			|| (run.every_time(c.tau, 100.0) && run.timeq >= 1000))
		{
			const auto name = _str(c.physics.Ra) + " " + _str(run.timeq);
			const auto snapshot = { fields.ksi, fields.omega, fields.T, fields.C,
				fields.buffer, fields.buffer2, fields.vx, fields.vy };
			write_fields2d(_path("output/fields"), name, c, snapshot, "ksi, omega, T, C, Tfull, Cfull, vx, vy");

			if (run.every_time(c.tau, 1))
			{
				write_x_line(last_y / 2, _path("output/lines"), name, c, snapshot,
					"ksi, omega, T, C, Tfull, Cfull, vx, vy");
			}
		}

		if (run.every_time(c.tau, 20))
		{
			backup.save(run.iter, run.timeq, run.call_i, c,
				{ fields.ksi, fields.omega, fields.T, fields.C, fields.C2 }, "ksi, omega, T, C, C2");
		}
	}

	inline void write_final_output(std::ostream& w_final, Backup& backup, Configuration& c,
		const RUN_STATE& run, const Arrays& fields, const StatValues& stat, FuncTimer& ftimer)
	{
		if (run.call_i == 0)
			w_final << "Ra, ksi_max, ksi_max2, omega_sum, Vmax, Ek, C_sum, time(sec), t, Nu, Shr, N_vortex, output_note" << std::endl;

		w_final << c.physics.Ra << " " << stat.ksi_max << " " << std::pow(stat.ksi_max, 2)
			<< " " << stat.omega_sum << " " << stat.Vmax << " " << stat.Ek << " " << stat.C_sum_signed
			<< " " << ftimer.update_and_get("main") << " " << run.timeq
			<< " " << stat.Nu.mean << " " << stat.Sh_C.mean << " " << stat.n_vortex
			<< " " << std::quoted(run.output_note) << std::endl;

		backup.save(run.iter, run.timeq, run.call_i, c,
			{ fields.ksi, fields.omega, fields.T, fields.C, fields.C2 }, "ksi, omega, T, C, C2");

		write_fields2d(_path("output/final"), _str(c.physics.Ra) + " " + _str(run.timeq), c,
			{ fields.ksi, fields.omega, fields.T, fields.C, fields.buffer, fields.buffer2, fields.vx, fields.vy },
			"ksi, omega, T, C, Tfull, Cfull, vx, vy");
	}

	class RunOutput
	{
		std::ostream& w_final;
		std::ostream& w_temporal;
		Backup& backup;
		FuncTimer& ftimer;
		StatValues stat{};
		RUN_STATE& run;
		Checker check_ksi, check_omega, check_ksi_max, check_Vmax, check_Ek;

	public:
		RunOutput(std::ostream& w_final_, std::ostream& w_temporal_, Backup& backup_,
			FuncTimer& ftimer_, RUN_STATE& run_)
			: w_final(w_final_), w_temporal(w_temporal_), backup(backup_), ftimer(ftimer_), run(run_),
			check_ksi(&stat.ksi_sum, &run.timeq, Checker::ExitType::Relative, "ksi", 1e-5),
			check_omega(&stat.omega_sum, &run.timeq, Checker::ExitType::Relative, "omega"),
			check_ksi_max(&stat.ksi_max, &run.timeq, Checker::ExitType::NoExit, "ksimax"),
			check_Vmax(&stat.Vmax, &run.timeq, Checker::ExitType::NoExit, "check_Vmax"),
			check_Ek(&stat.Ek, &run.timeq, Checker::ExitType::NoExit, "check_Ek")
		{
		}

		void after_step(Configuration& c, Arrays& fields)
		{
			const bool first_step = run.iter == 1;
			if (first_step
				|| (run.every_time(c.tau, 0.1) && run.timeq < 1000)
				|| (run.every_time(c.tau, 10.0) && run.timeq >= 1000))
			{
				collect_statistics(c, run, fields, stat);
				check_ksi.update(first_step);
				check_omega.update(first_step);
				check_ksi_max.update(first_step);
				check_Vmax.update(first_step);
				check_Ek.update(first_step);

				write_step_output(w_temporal, backup, c, run, fields, stat, ftimer,
					check_ksi, check_omega, check_ksi_max, check_Vmax, check_Ek);
				if (run.timeq >= run.timeq_minimal && check_ksi.ready_to_exit) run.stop_signal = 1;
			}

			if (run.stop_signal > 0)
				write_final_output(w_final, backup, c, run, fields, stat, ftimer);
		}
	};
}
