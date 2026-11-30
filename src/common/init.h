#pragma once

#include <cmath>
#include <fstream>
#include <string>
#include "utilities.h"
#include "types.h"

inline Grid make_fd_grid(double Lx, double Ly, double Lz, unsigned int nx, unsigned int ny, unsigned int nz)
{
	Grid grid{};
	grid.Lx = Lx;
	grid.Ly = Ly;
	grid.Lz = Lz;
	grid.nx = nx;
	grid.ny = ny;
	grid.nz = nz;
	grid.hx = nx > 0 ? Lx / nx : 0.0;
	grid.hy = ny > 0 ? Ly / ny : 0.0;
	grid.hz = nz > 0 ? Lz / nz : 0.0;

	if (nz > 0)
	{
		grid.dim = 3;
		grid.Sx = grid.hy * grid.hz;
		grid.Sy = grid.hx * grid.hz;
		grid.Sz = grid.hx * grid.hy;
		grid.dV = grid.hx * grid.hy * grid.hz;
		grid.offset = nx + 1;
		grid.offset2 = grid.offset * (ny + 1);
		grid.N = grid.offset2 * (nz + 1);
	}
	else if (ny > 0)
	{
		grid.dim = 2;
		grid.Sx = grid.hy;
		grid.Sy = grid.hx;
		grid.dV = grid.hx * grid.hy;
		grid.offset = nx + 1;
		grid.N = grid.offset * (ny + 1);
	}
	else if (nx > 0)
	{
		grid.dim = 1;
		grid.Sx = 1.0;
		grid.dV = grid.hx;
		grid.N = nx + 1;
	}
	return grid;
}

inline void set_angles(Physics& physics, double alpha, double beta)
{
	auto component = [](double angle, double (*trig)(double))
	{
		constexpr double pi = 3.1415926535897932384626433832795;
		return std::floor(trig(angle * pi / 180.0) * 1e+10) / 1e+10;
	};
	physics.grav_x = physics.density_x = component(alpha, std::sin);
	physics.grav_y = physics.density_y = component(alpha, std::cos);
	physics.vibr_x = component(beta, std::sin);
	physics.vibr_y = component(beta, std::cos);
}

void init_parameters(Configuration& c, RUN_STATE& run, const std::string& file_name = "parameters.txt")
{
	ReadingFile par(file_name);
	par.reading<int>(run.read_recovery, "continue", 0); // 0 - full start, 1 - full continue, 2 - read fields, state is clear
	par.reading<int>(run.compute_mode, "cpu", 1);
	par.reading<double>(run.timeq_limit, "time_limit", 20000);
	par.reading<double>(run.timeq_minimal, "time_minimal", 0);
	par.reading<int>(run.call_max, "call_max", 100);
	par.reading<int>(run.full_reset, "full_reset", 0);
	par.reading<double>(run.incr_parameter, "increment", -20);
	par.reading<unsigned int>(run.heatflux, "heatflux", 1);
	par.reading<unsigned int>(run.full_fields, "full_fields", 1);
	par.reading_string(run.note, "note", "");

	int bc;
	par.reading<int>(bc, "xbc", 0); c.xbc = static_cast<bc_type>(bc);
	par.reading<int>(bc, "ybc", 0); c.ybc = static_cast<bc_type>(bc);

	auto& grid = c.grid;
	par.reading<double>(grid.Ly, "Ly", 1.0);
	par.reading<double>(grid.Lx, "Lx", 1.0);
	par.reading<unsigned int>(grid.nx, "nx", 20);
	par.reading<unsigned int>(grid.ny, "ny", 20);
	grid = make_fd_grid(grid.Lx, grid.Ly, grid.Lz,
		static_cast<unsigned int>(grid.Lx) * grid.nx,
		static_cast<unsigned int>(grid.Ly) * grid.ny,
		static_cast<unsigned int>(grid.Ly) * grid.nz);

	auto& physics = c.physics;
	par.reading<double>(physics.Ra, "Ra", 5000);
	par.reading<double>(physics.Rad, "Rad", 5000);
	par.reading<double>(physics.Re, "Re", 1.0);
	par.reading<double>(physics.Pr, "Pr", 10);
	par.reading<double>(physics.Le, "Le", 130);
	par.reading<double>(physics.Sc, "Sc", 1000);
	par.reading<double>(physics.Sc2, "Sc2", 1000);
	par.reading<double>(physics.psi, "psi", -0.2);
	par.reading<double>(physics.psi2, "psi2", 0.0);
	par.reading<double>(physics.K, "K", 0);
	par.reading<double>(c.tau, "tau", 0.0001);

	set_angles(physics, 0.0, 0.0);

	addFolder("output");
	addFolder("output/fields");
	addFolder("output/final");
	addFolder("output/lines");
}

void init_fields(const Configuration& c, Arrays& h)
{
	const auto& grid = c.grid;
	const auto& physics = c.physics;
	double PI = acos(-1);
	//for (unsigned int k = 0; k <= grid.nz; k++) {
		for (unsigned int j = 0; j <= grid.ny; j++) {
			for (unsigned int i = 0; i <= grid.nx; i++)
			{
				unsigned int q = i + grid.offset * j;
				double y = grid.hy * j;
				double x = grid.hx * i;
				h.ksi[q] = h.ksi0[q] = 0;
				h.omega[q] = h.omega0[q] = 0;
				//h.C[q] = h.C0[q] = y - 1;
				//h.T[q] = h.T0[q] = y - 1;

				//if (y > 0.5) h.C[q] += 0.5;
				//else h.C[q] += -0.5;
				//h.ksi[q] = (1e-6) * sin(2 * PI * x / grid.Lx) * sin(PI * y);
				//h.C0[q] = h.C[q] = (1-y)  + (1e-6) * sin(2 * PI * x / grid.Lx) * (1.0 - y);

				//h.C[q] = h.C0[q] = (1 - y) * physics.psi;
				//h.T[q] = h.T0[q] = 1 - y;
				h.T0[q] = h.T[q] = (1e-5) * sin(2 * PI * x / grid.Lx) * (1 - y);
				h.C0[q] = h.C[q] = (1e-5) * sin(2 * PI * x / grid.Lx) * (1 - y) * physics.psi;
				h.C20[q] = h.C2[q] = (1e-5) * sin(2 * PI * x / grid.Lx) * (1 - y) * physics.psi2;
			}
		}
	//}
}

void init_run(Backup& backup, RUN_STATE& run, Configuration& c, Arrays& h,
	std::ofstream& w_final, std::ofstream& w_temporal)
{
	if (!run.read_recovery ||
		backup.read(run.iter, run.timeq, run.call_i, c, { h.ksi, h.omega, h.T, h.C, h.C2 }, run.read_recovery == 1) != 0)
	{
		run.read_recovery = 0;
		init_fields(c, h);
	}
	else if (run.compute_mode > 0)
	{
		for (unsigned int l = 0; l < c.grid.N; ++l)
		{
			h.ksi0[l] = h.ksi[l];
			h.omega0[l] = h.omega[l];
			h.T0[l] = h.T[l];
			h.C0[l] = h.C[l];
			h.C20[l] = h.C2[l];
		}
	}

	const auto open_type = run.read_recovery == 1 ? std::ofstream::app : std::ofstream::out;
	w_final.open("w_final.dat", open_type);
	w_temporal.open("w_temporal.dat", open_type);
	if (run.read_recovery == 0 || run.read_recovery == 2) deleteFilesInDirectory(L"output/fields");
}
