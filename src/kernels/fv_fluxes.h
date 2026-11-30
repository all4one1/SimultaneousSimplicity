#pragma once

//
//
//__device__ double west(double* f, unsigned int l, int bc = 0, double bc_val = 0)
//{
//	if (bc == 0)		return (f[l] - f[l - 1]) / dev.grid.hx;
//	else if (bc == 1)	return (f[l] - bc_val) / (0.5 * dev.grid.hx);
//	else if (bc == 2)	return (bc_val);
//	else if (bc == 3)   return (f[l] - f[l + (dev.grid.nx - 1)]) / dev.grid.hx;
//}
//
//__device__ double east(double* f, unsigned int l, int bc = 0, double bc_val = 0)
//{
//	if (bc == 0)		return (f[l + 1] - f[l]) / dev.grid.hx;
//	else if (bc == 1)	return (bc_val - f[l]) / (0.5 * dev.grid.hx);
//	else if (bc == 2)	return (bc_val);
//	else if (bc == 3)   return (f[(dev.grid.nx - 1)] - f[l]) / dev.grid.hx;
//}
//
//__device__ double south(double* f, unsigned int l, int bc = 0, double bc_val = 0)
//{
//	if (bc == 0)		return (f[l] - f[l - dev.grid.offset]) / dev.grid.hy;
//	else if (bc == 1)	return (f[l] - bc_val) / (0.5 * dev.grid.hy);
//	else if (bc == 2)	return (bc_val);
//	else if (bc == 3)   return (f[l] - f[l + dev.grid.offset * (dev.grid.ny - 1)]) / dev.grid.hy;
//}
//
//__device__ double north(double* f, unsigned int l, int bc = 0, double bc_val = 0)
//{
//	if (bc == 0)		return (f[l + dev.grid.offset] - f[l]) / dev.grid.hy;
//	else if (bc == 1)	return (bc_val - f[l]) / (0.5 * dev.grid.hy);
//	else if (bc == 2)	return (bc_val);
//	else if (bc == 3)   return (dev.grid.offset * f[(dev.grid.ny - 1)] - f[l]) / dev.grid.hy;
//}
