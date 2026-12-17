#pragma once

#include <cstddef>
#include <type_traits>

enum bc_type { closed = 0, periodic = 1, Dirichlet = 2, Neumann = 3, not_boundary = 4 };
enum domain_config { closed_box, open_tube, periodic_cell };
enum field_name {
	field_T, field_vx, field_vy, field_p, field_p_prime, field_vx_prime, field_vy_prime,
	field_C, field_mu, field_C2, field_mu2, field_C3, field_mu3, field_stream, field_omega, field_count
};
//enum enumside { west, east, south, north, front, back, inner };

enum class MathBoundary { Dirichlet, Neumann, periodic, not_boundary, array_value, complex, LinearExtrapolation };
enum class Side { center, west, east, south, north, front, back };
enum class Component { x, y, z };

enum class SolverMode
{
	CudaStream = 0,
	ExplicitStream = 1,
	ImplicitStream = 2,
	FvProjection = 3,
	FvHeat = 4
};

inline bool is_fv(SolverMode mode)
{
	return mode == SolverMode::FvProjection || mode == SolverMode::FvHeat;
}


struct Grid
{
	double Lx, Ly, Lz;
	double hx, hy, hz;
	double Sx, Sy, Sz, dV;
	unsigned int nx, ny, nz, dim;
	unsigned int nx_points, ny_points;
	unsigned int N, offset, offset2;

	double x(unsigned int i) const noexcept
	{
		return (i + (nx_points == nx ? 0.5 : 0.0)) * hx;
	}

	double y(unsigned int j) const noexcept
	{
		return (j + (ny_points == ny ? 0.5 : 0.0)) * hy;
	}

	std::size_t bytes() const noexcept
	{
		return std::size_t{N} * sizeof(double);
	}
};

struct Physics
{
	double Ra, Rad, Rav, Re, Pe, Pr, Le;
	double Sc, Sc2, Sc11, Sc12, Sc21, Sc22;
	double psi, psi1, psi2, psiS;
	double Q, K, M, A, Ca, Gr;
	double grav_x, grav_y, grav_z;
	double vibr_x, vibr_y, vibr_z;
	double density_x, density_y, density_z;
};

struct Configuration
{
	Grid grid;
	Physics physics;
	double tau;
	bc_type xbc, ybc, zbc;
	domain_config domain;
};

static_assert(std::is_trivial<Configuration>::value && std::is_standard_layout<Configuration>::value,
	"Configuration must support copying to CUDA constant memory.");

struct PhysicalValues
{
	double Ek, Vmax, AM, AMx, AMy, AMz;
};

struct StatValues 
{
	double ksi_max = 0, ksi_sum = 0, omega_max = 0, omega_sum = 0, C_sum = 0, C_sum_signed = 0;
	double NuTop = 0, NuDown = 0, ShrTop = 0, ShrDown = 0;
	double Nu = 0, Shr = 0;
	double Nu2 = 0, Shr2 = 0;
	double Vmax = 0, Vx = 0, Vy = 0, Ek = 0;
	double Cu = 0, Pe = 0;
	unsigned int n_vortex;
};


struct Arrays
{
	double* p, * p0, * ux, * uy, * uz, * vx, * vy, * vz, * buffer, *buffer2, *rhs;
	double* T, * T0, * C, * C0, * C2, * C20, * C3, * C30, * mu, * mu0;
	double* omega, * omega0, * ksi, * ksi0;
	double* src_x, * src_y, * src_z;
	size_t total_bytes, Nbytes;
	size_t N = 0;
};

