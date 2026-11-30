#pragma once
#include "stream.h"
#include "stdio.h"
#include <stdlib.h>
#include <math.h>

#include "deriv.h"

__global__ void check()
{
	printf("\n thread x:%i y:%i, information copied from device:\n", threadIdx.x, threadIdx.y);
	printf("Ra= %f Pr=%f \n", dev.physics.Ra, dev.physics.Pr);
	printf("Rav= %f K=%f Le=%f Rad=%f \n", dev.physics.Rav, dev.physics.K, dev.physics.Le, dev.physics.Rad);
	printf("psi1= %f psi2= %f psiS= %f\n", dev.physics.psi1, dev.physics.psi2, dev.physics.psiS);
	printf("Sc1= %f Sc2=%f \n", dev.physics.Sc11, dev.physics.Sc22);
	printf("dim= %i \n", dev.grid.dim);
	printf("hx= %f hy=%f hz=%f \n", dev.grid.hx, dev.grid.hy, dev.grid.hz);
	printf("tau= %20.16f  \n", dev.tau);
	printf("nx= %i ny=%i nz=%i N=%i \n", dev.grid.nx, dev.grid.ny, dev.grid.nz, dev.grid.N);
	printf("Lx= %f Ly=%f Lz=%f \n", dev.grid.Lx, dev.grid.Ly, dev.grid.Lz);
	printf("offset= %i offset2=%i \n", dev.grid.offset, dev.grid.offset2);
	printf("grav_x= %f grav_y= %f \n", dev.physics.grav_x, dev.physics.grav_y);
	printf("vibr_x= %f vibr_y= %f \n", dev.physics.vibr_x, dev.physics.vibr_y);
	printf("density_x= %f density_y= %f \n", dev.physics.density_x, dev.physics.density_y);
	printf("xbc= %i, ybc= %i, zbc= %i \n", (int)dev.xbc, (int)dev.ybc, (int)dev.zbc);
	printf("A= %f Ca= %f Gr = %f\n", dev.physics.A, dev.physics.Ca, dev.physics.Gr);

	printf("\n");
}

__global__ void swap_one(double* f_old, double* f_new)
{
	unsigned int l = blockIdx.x * blockDim.x + threadIdx.x;
	if (l < dev.grid.N)
		f_old[l] = f_new[l];
}

__global__ void swap_two(double* f_old, double* f_new, double* f2_old, double* f2_new)
{
	unsigned int l = blockIdx.x * blockDim.x + threadIdx.x;
	if (l < dev.grid.N)
	{
		f_old[l] = f_new[l];
		f2_old[l] = f2_new[l];
	}	
}

__global__ void swap_three(double* f_old, double* f_new, double* f2_old, double* f2_new, double* f3_old, double* f3_new)
{
	unsigned int l = blockIdx.x * blockDim.x + threadIdx.x;
	if (l < dev.grid.N)
	{
		f_old[l] = f_new[l];
		f2_old[l] = f2_new[l];
		f3_old[l] = f3_new[l];
	}
}





namespace stream_cuda
{
	#define VX_ dy1(l, ksi)
	#define VY_ -dx1(l, ksi)
	__global__ void vorticity(double* omega_new, double* omega, double* ksi, double* T, double* C)
	{
		unsigned int i = threadIdx.x + blockIdx.x * blockDim.x;
		unsigned int j = threadIdx.y + blockIdx.y * blockDim.y;
		unsigned int l = i + dev.grid.offset * j;

		auto InnerComputng = [&](unsigned int l)
		{
			return omega[l] + dev.tau * (
				(dx1(l, ksi) * dy1(l, omega) - dy1(l, ksi) * dx1(l, omega)) //nonlinear term
				+ (dx2(l, omega) + dy2(l, omega)) /** dev.physics.Pr*/

				+ dev.physics.grav_y * dev.physics.Ra / dev.physics.Pr * (dx1(l, T) - dev.physics.density_x)
				- dev.physics.grav_x * dev.physics.Ra / dev.physics.Pr * (dy1(l, T) - dev.physics.density_y)

				+ dev.physics.grav_y * dev.physics.Ra / dev.physics.Pr * dev.physics.K * (dx1(l, C) - dev.physics.density_x)
				- dev.physics.grav_x * dev.physics.Ra / dev.physics.Pr * dev.physics.K * (dy1(l, C) - dev.physics.density_y)
				);            
		};


		if (i <= dev.grid.nx && j <= dev.grid.ny && l < dev.grid.N)
		{
			/*	INNER	*/
			if (i > 0 && i < dev.grid.nx && j > 0 && j < dev.grid.ny)
			{
				omega_new[l] = InnerComputng(l);
			}
			else
			{
				if (j == 0 && (i > 0 && i < dev.grid.nx))
				{
					omega_new[l] = -0.5 / (dev.grid.hy * dev.grid.hy) * (8.0 * ksi[l + dev.grid.offset] - ksi[l + dev.grid.offset * 2]);
					return;
				}
				else if (j == dev.grid.ny && (i > 0 && i < dev.grid.nx))
				{
					omega_new[l] = -0.5 / (dev.grid.hy * dev.grid.hy) * (8.0 * ksi[l - dev.grid.offset] - ksi[l - dev.grid.offset * 2]);
					return;
				}

				if (dev.xbc == closed)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
						omega_new[l] = -0.5 / (dev.grid.hx * dev.grid.hx) * (8.0 * ksi[l + 1] - ksi[l + 2]);
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
						omega_new[l] = -0.5 / (dev.grid.hx * dev.grid.hx) * (8.0 * ksi[l - 1] - ksi[l - 2]);
					return;
				}
				else if (dev.xbc == periodic)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						unsigned int ll = dev.grid.nx - 1 + dev.grid.offset * j;
						omega_new[l] = InnerComputng(ll);
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						unsigned int ll = 1 + dev.grid.offset * j;
						omega_new[l] = InnerComputng(ll);
						return;
					}
				}
				{
					omega_new[l] = 0;
					omega_new[l] = 0;
				}

			}
		}

	}

	__global__ void vorticity_full(double* omega_new, double* omega, double* ksi, double* T, double* C)
	{
		unsigned int i = threadIdx.x + blockIdx.x * blockDim.x;
		unsigned int j = threadIdx.y + blockIdx.y * blockDim.y;
		unsigned int l = i + dev.grid.offset * j;

		auto InnerComputng = [&](unsigned int l)
			{
				return omega[l] + dev.tau * (
					(dx1(l, ksi) * dy1(l, omega) - dy1(l, ksi) * dx1(l, omega)) //nonlinear term
					+ (dx2(l, omega) + dy2(l, omega)) /** dev.physics.Pr*/

					+ dev.physics.grav_y * dev.physics.Ra / dev.physics.Pr * (dx1(l, T))
					- dev.physics.grav_x * dev.physics.Ra / dev.physics.Pr * (dy1(l, T))

					+ dev.physics.grav_y * dev.physics.Ra / dev.physics.Pr * dev.physics.K * (dx1(l, C))
					- dev.physics.grav_x * dev.physics.Ra / dev.physics.Pr * dev.physics.K * (dy1(l, C))
					);
			};


		if (i <= dev.grid.nx && j <= dev.grid.ny && l < dev.grid.N)
		{
			/*	INNER	*/
			if (i > 0 && i < dev.grid.nx && j > 0 && j < dev.grid.ny)
			{
				omega_new[l] = InnerComputng(l);
			}
			else
			{
				if (j == 0 && (i > 0 && i < dev.grid.nx))
				{
					omega_new[l] = -0.5 / (dev.grid.hy * dev.grid.hy) * (8.0 * ksi[l + dev.grid.offset] - ksi[l + dev.grid.offset * 2]);
					return;
				}
				else if (j == dev.grid.ny && (i > 0 && i < dev.grid.nx))
				{
					omega_new[l] = -0.5 / (dev.grid.hy * dev.grid.hy) * (8.0 * ksi[l - dev.grid.offset] - ksi[l - dev.grid.offset * 2]);
					return;
				}

				if (dev.xbc == closed)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
						omega_new[l] = -0.5 / (dev.grid.hx * dev.grid.hx) * (8.0 * ksi[l + 1] - ksi[l + 2]);
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
						omega_new[l] = -0.5 / (dev.grid.hx * dev.grid.hx) * (8.0 * ksi[l - 1] - ksi[l - 2]);
					return;
				}
				else if (dev.xbc == periodic)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						unsigned int ll = dev.grid.nx - 1 + dev.grid.offset * j;
						omega_new[l] = InnerComputng(ll);
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						unsigned int ll = 1 + dev.grid.offset * j;
						omega_new[l] = InnerComputng(ll);
						return;
					}
				}
				{
					omega_new[l] = 0;
					omega_new[l] = 0;
				}

			}
		}

	}


	__global__ void make_velocity_from_stream(double* ksi, double* vx, double* vy)
	{
		unsigned int i = threadIdx.x + blockIdx.x * blockDim.x;
		unsigned int j = threadIdx.y + blockIdx.y * blockDim.y;
		unsigned int l = i + dev.grid.offset * j;

		if (i <= dev.grid.nx && j <= dev.grid.ny && l < dev.grid.N)
		{
			/*	INNER	*/
			if (i > 0 && i < dev.grid.nx && j > 0 && j < dev.grid.ny)
			{
				vx[l] = dy1(l, ksi);
				vy[l] = -dx1(l, ksi);
			}
			else
			{
				if (j == 0 && (i > 0 && i < dev.grid.nx))
				{
					vx[l] = vy[l] = 0.0;
					return;
				}
				else if (j == dev.grid.ny && (i > 0 && i < dev.grid.nx))
				{
					vx[l] = vy[l] = 0.0;
					return;
				}

				if (dev.xbc == closed)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
						vx[l] = vy[l] = 0.0;
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
						vx[l] = vy[l] = 0.0;
					return;
				}
				else if (dev.xbc == periodic)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						int ll = dev.grid.nx - 1 + dev.grid.offset * j;
						vx[l] = dy1(ll, ksi);
						vy[l] = -dx1(ll, ksi);
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						int ll = 1 + dev.grid.offset * j;
						vx[l] = dy1(ll, ksi);
						vy[l] = -dx1(ll, ksi);
						return;
					}
				}
				{
					vx[l] = 0;
					vy[l] = 0;
				}

			}
		}
	}

	__global__ void poisson_stream(double* ksi_new, double* ksi, double* omega)
	{
		unsigned int i = threadIdx.x + blockIdx.x * blockDim.x;
		unsigned int j = threadIdx.y + blockIdx.y * blockDim.y;
		unsigned int l = i + dev.grid.offset * j;

		double tau = 0.2 * dev.grid.hx * dev.grid.hy;

		if (i <= dev.grid.nx && j <= dev.grid.ny && l < dev.grid.N)
		{
			/*	INNER	*/
			if (i > 0 && i < dev.grid.nx && j > 0 && j < dev.grid.ny)
			{
				ksi_new[l] = ksi[l] + tau * (dx2(l, ksi) + dy2(l, ksi) + omega[l]);
			}
			else
			{
				if (j == 0 && (i > 0 && i < dev.grid.nx))
				{
					ksi_new[l] = 0.0;
					return;
				}
				else if (j == dev.grid.ny && (i > 0 && i < dev.grid.nx))
				{
					ksi_new[l] = 0.0;
					return;
				}

				if (dev.xbc == closed)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
						ksi_new[l] = 0.0;
						//ksi_new[l] = dx1_eq_0_forward(l, ksi);
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
						ksi_new[l] = 0.0;
						//ksi_new[l] = dx1_eq_0_back(l, ksi);
					return;
				}
				else if (dev.xbc == periodic)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						int ll = dev.grid.nx - 1 + dev.grid.offset * j;
						ksi_new[l] = ksi[ll] + tau * (dx2(ll, ksi) + dy2(ll, ksi) + omega[ll]);
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						int ll = 1 + dev.grid.offset * j;
						ksi_new[l] = ksi[ll] + tau * (dx2(ll, ksi) + dy2(ll, ksi) + omega[ll]);
						return;
					}
				}
				{
					ksi_new[l] = 0;
				}

			}
		}

	}

	__global__ void disturb(unsigned int i, unsigned int j, double* f, double value)
	{
		f[i + dev.grid.offset * j] = value;
	}

	__global__ void temperature_2d(double* T, double* T0, double* ksi)
	{
		unsigned int i = threadIdx.x + blockIdx.x * blockDim.x;
		unsigned int j = threadIdx.y + blockIdx.y * blockDim.y;
		unsigned int l = i + dev.grid.offset * j;

		if (i <= dev.grid.nx && j <= dev.grid.ny && l < dev.grid.N)
		{
			/*	INNER	*/
			if (i > 0 && i < dev.grid.nx && j > 0 && j < dev.grid.ny)
			{
				T[l] = T0[l]
					+ dev.tau * (
						- dy1(l, ksi) * dx1(l, T0) + dx1(l, ksi) * dy1(l, T0)
						+ (VX_ * dev.physics.density_x + VY_ * dev.physics.density_y)

						+ (dx2(l, T0) + dy2(l, T0)) / dev.physics.Pr
						);
				return;
			}

			else
			{
				if (j == 0)
				{
					T[l] = 0.0;
					return;
				}
				else if (j == dev.grid.ny)
				{
					T[l] = 0.0;
					return;
				}

				if (dev.xbc == closed)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						T[l] = dx1_eq_0_forward(l, T0);
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						T[l] = dx1_eq_0_back(l, T0);
						return;
					}

				}
				else if (dev.xbc == periodic)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						int ll = dev.grid.nx - 1 + dev.grid.offset * j;
						T[l] = T0[ll];
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						int ll = 1 + dev.grid.offset * j;
						T[l] = T0[ll];
						return;
					}

				}

				T[l] = 0;
			}
		}
	}


	__global__ void temperature_2d_flux(double* T, double* T0, double* ksi)
	{
		unsigned int i = threadIdx.x + blockIdx.x * blockDim.x;
		unsigned int j = threadIdx.y + blockIdx.y * blockDim.y;
		unsigned int l = i + dev.grid.offset * j;

		if (i <= dev.grid.nx && j <= dev.grid.ny && l < dev.grid.N)
		{
			/*	INNER	*/
			if (i > 0 && i < dev.grid.nx && j > 0 && j < dev.grid.ny)
			{
				T[l] = T0[l]
					+ dev.tau * (
						-dy1(l, ksi) * dx1(l, T0) + dx1(l, ksi) * dy1(l, T0)
						+ (VX_ * dev.physics.density_x + VY_ * dev.physics.density_y)

						+ (dx2(l, T0) + dy2(l, T0)) / dev.physics.Pr
						);
					return;
			}

			else
			{
				if (j == 0)
				{
					T[l] = dy1_eq_0_up(l, T0);
					return;
				}
				else if (j == dev.grid.ny)
				{
					T[l] = dy1_eq_0_down(l, T0);
					return;
				}

				if (dev.xbc == closed)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						T[l] = dx1_eq_0_forward(l, T0);
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						T[l] = dx1_eq_0_back(l, T0);
						return;
					}

				}
				else if (dev.xbc == periodic)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						int ll = dev.grid.nx - 1 + dev.grid.offset * j;
						T[l] = T0[ll];
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						int ll = 1 + dev.grid.offset * j;
						T[l] = T0[ll];
						return;
					}

				}

				T[l] = 0;
			}
		}
	}
	__global__ void temperature_2d_flux_full(double* T, double* T0, double* ksi)
	{
		unsigned int i = threadIdx.x + blockIdx.x * blockDim.x;
		unsigned int j = threadIdx.y + blockIdx.y * blockDim.y;
		unsigned int l = i + dev.grid.offset * j;

		if (i <= dev.grid.nx && j <= dev.grid.ny && l < dev.grid.N)
		{
			/*	INNER	*/
			if (i > 0 && i < dev.grid.nx && j > 0 && j < dev.grid.ny)
			{
				T[l] = T0[l]
					+ dev.tau * (
						-dy1(l, ksi) * dx1(l, T0) + dx1(l, ksi) * dy1(l, T0)
						+ (dx2(l, T0) + dy2(l, T0)) / dev.physics.Pr
						);
					return;
			}

			else
			{
				if (j == 0)
				{
					T[l] = dy1_eq_0_up(l, T0) - (-1 * dev.grid.hy * 2.0 / 3.0);
					return;
				}
				else if (j == dev.grid.ny)
				{
					T[l] = dy1_eq_0_down(l, T0) + (-1 * dev.grid.hy * 2.0 / 3.0);
					return;
				}

				if (dev.xbc == closed)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						T[l] = dx1_eq_0_forward(l, T0);
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						T[l] = dx1_eq_0_back(l, T0);
						return;
					}

				}
				else if (dev.xbc == periodic)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						int ll = dev.grid.nx - 1 + dev.grid.offset * j;
						T[l] = T0[ll];
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						int ll = 1 + dev.grid.offset * j;
						T[l] = T0[ll];
						return;
					}

				}

				T[l] = 0;
			}
		}
	}



	__global__ void concentration_2d(double* C, double* C0, double* ksi)
	{
		unsigned int i = threadIdx.x + blockIdx.x * blockDim.x;
		unsigned int j = threadIdx.y + blockIdx.y * blockDim.y;
		unsigned int l = i + dev.grid.offset * j;

		if (i <= dev.grid.nx && j <= dev.grid.ny && l < dev.grid.N)
		{
			/*	INNER	*/
			if (i > 0 && i < dev.grid.nx && j > 0 && j < dev.grid.ny)
			{
				C[l] = C0[l]
					+ dev.tau * (
						-dy1(l, ksi) * dx1(l, C0) + dx1(l, ksi) * dy1(l, C0)
						+ (VX_ * dev.physics.density_x + VY_ * dev.physics.density_y)

						+ (dx2(l, C0) + dy2(l, C0)) / (dev.physics.Le * dev.physics.Pr)
						);
				return;
			}

			else
			{
				if (j == 0)
				{
					C[l] = dy1_eq_0_up(l, C0);
					return;
				}
				else if (j == dev.grid.ny)
				{
					C[l] = dy1_eq_0_down(l, C0);
					return;
				}

				if (dev.xbc == closed)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						C[l] = dx1_eq_0_forward(l, C0);
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						C[l] = dx1_eq_0_back(l, C0);
						return;
					}

				}
				else if (dev.xbc == periodic)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						int ll = dev.grid.nx - 1 + dev.grid.offset * j;
						C[l] = C0[ll];
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						int ll = 1 + dev.grid.offset * j;
						C[l] = C0[ll];
						return;
					}

				}

				C[l] = 0;
			}
		}
	}


	__global__ void concentration_2d_full(double* C, double* C0, double* ksi)
	{
		unsigned int i = threadIdx.x + blockIdx.x * blockDim.x;
		unsigned int j = threadIdx.y + blockIdx.y * blockDim.y;
		unsigned int l = i + dev.grid.offset * j;

		if (i <= dev.grid.nx && j <= dev.grid.ny && l < dev.grid.N)
		{
			/*	INNER	*/
			if (i > 0 && i < dev.grid.nx && j > 0 && j < dev.grid.ny)
			{
				C[l] = C0[l]
					+ dev.tau * (
						-dy1(l, ksi) * dx1(l, C0) + dx1(l, ksi) * dy1(l, C0)
						+ (dx2(l, C0) + dy2(l, C0)) / (dev.physics.Le * dev.physics.Pr)
						);
					return;
			}

			else
			{
				if (j == 0)
				{
					C[l] = dy1_eq_0_up(l, C0) - (-1 * dev.grid.hy * 2.0 / 3.0);
					return;
				}
				else if (j == dev.grid.ny)
				{
					C[l] = dy1_eq_0_down(l, C0) + (-1 * dev.grid.hy * 2.0 / 3.0);
					return;
				}

				if (dev.xbc == closed)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						C[l] = dx1_eq_0_forward(l, C0);
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						C[l] = dx1_eq_0_back(l, C0);
						return;
					}

				}
				else if (dev.xbc == periodic)
				{
					if (i == 0 && (j > 0 && j < dev.grid.ny))
					{
						int ll = dev.grid.nx - 1 + dev.grid.offset * j;
						C[l] = C0[ll];
						return;
					}
					if (i == dev.grid.nx && (j > 0 && j < dev.grid.ny))
					{
						int ll = 1 + dev.grid.offset * j;
						C[l] = C0[ll];
						return;
					}

				}

				C[l] = 0;
			}
		}
	}
}

