//#pragma once
#ifndef DERIV_H  
#define DERIV_H 


__device__  double dx1(unsigned int l, double* f) {
	return 0.5 * (f[l + 1] - f[l - 1]) / dev.grid.hx;
}
__device__  double dy1(unsigned int l, double* f) {
	return 0.5 * (f[l + dev.grid.offset] - f[l - dev.grid.offset]) / dev.grid.hy;
}
__device__  double dz1(unsigned int l, double* f) {
	return 0.5 * (f[l + dev.grid.offset2] - f[l - dev.grid.offset2]) / dev.grid.hz;
}


__device__  double dx1_forward(unsigned int l, double* f) {
	return -0.5 * (3.0 * f[l] - 4.0 * f[l + 1] + f[l + 2]) / dev.grid.hx;
}
__device__  double dx1_back(unsigned int l, double* f) {
	return  0.5 * (3.0 * f[l] - 4.0 * f[l - 1] + f[l - 2]) / dev.grid.hx;
}
__device__  double dy1_up(unsigned int l, double* f) {
	return  -0.5 * (3.0 * f[l] - 4.0 * f[l + dev.grid.offset] + f[l + dev.grid.offset * 2]) / dev.grid.hy;
}
__device__  double dy1_down(unsigned int l, double* f) {
	return  0.5 * (3.0 * f[l] - 4.0 * f[l - dev.grid.offset] + f[l - dev.grid.offset * 2]) / dev.grid.hy;
}
__device__  double dz1_increase(unsigned int l, double* f) {
	return  -0.5 * (3.0 * f[l] - 4.0 * f[l + dev.grid.offset2] + f[l + dev.grid.offset2 * 2]) / dev.grid.hz;
}
__device__  double dz1_decrease(unsigned int l, double* f) {
	return  0.5 * (3.0 * f[l] - 4.0 * f[l - dev.grid.offset2] + f[l - dev.grid.offset2 * 2]) / dev.grid.hz;
}

__device__  double dx1_eq_0_forward(unsigned int l, double* f) {
	return (4.0 * f[l + 1] - f[l + 2]) / 3.0;
}
__device__  double dx1_eq_0_back(unsigned int l, double* f) {
	return (4.0 * f[l - 1] - f[l - 2]) / 3.0;
}

__device__  double dy1_eq_0_up(unsigned int l, double* f) {
	return (4.0 * f[l + dev.grid.offset] - f[l + 2 * dev.grid.offset]) / 3.0;
}
__device__  double dy1_eq_0_down(unsigned int l, double* f) {
	return (4.0 * f[l - dev.grid.offset] - f[l - 2 * dev.grid.offset]) / 3.0;
}

__device__  double dz1_eq_0_increase(unsigned int l, double* f) {
	return (4.0 * f[l + dev.grid.offset2] - f[l + 2 * dev.grid.offset2]) / 3.0;
}
__device__  double dz1_eq_0_decrease(unsigned int l, double* f) {
	return (4.0 * f[l - dev.grid.offset2] - f[l - 2 * dev.grid.offset2]) / 3.0;
}



__device__  double dx2(unsigned int l, double* f) {
	return (f[l + 1] - 2.0 * f[l] + f[l - 1]) / (dev.grid.hx * dev.grid.hx);
}
__device__  double dy2(unsigned int l, double* f) {
	return (f[l + dev.grid.offset] - 2.0 * f[l] + f[l - dev.grid.offset]) / (dev.grid.hy * dev.grid.hy);
}
__device__  double dz2(unsigned int l, double* f) {
	return (f[l + dev.grid.offset2] - 2.0 * f[l] + f[l - dev.grid.offset2]) / (dev.grid.hz * dev.grid.hz);
}


__device__  double dx2_forward(unsigned int l, double* f) {
	return (2.0 * f[l] - 5.0 * f[l + 1] + 4.0 * f[l + 2] - f[l + 3]) / (dev.grid.hx * dev.grid.hx);
}
__device__  double dx2_back(unsigned int l, double* f) {
	return (2.0 * f[l] - 5.0 * f[l - 1] + 4.0 * f[l - 2] - f[l - 3]) / (dev.grid.hx * dev.grid.hx);
}
__device__  double dy2_up(unsigned int l, double* f) {
	return (2.0 * f[l] - 5.0 * f[l + dev.grid.offset] + 4.0 * f[l + 2 * dev.grid.offset] - f[l + 3 * dev.grid.offset]) / (dev.grid.hy * dev.grid.hy);
}
__device__  double dy2_down(unsigned int l, double* f) {
	return (2.0 * f[l] - 5.0 * f[l - dev.grid.offset] + 4.0 * f[l - 2 * dev.grid.offset] - f[l - 3 * dev.grid.offset]) / (dev.grid.hy * dev.grid.hy);
}
__device__  double dz2_increase(unsigned int l, double* f) {
	return (2.0 * f[l] - 5.0 * f[l + dev.grid.offset2] + 4.0 * f[l + 2 * dev.grid.offset2] - f[l + 3 * dev.grid.offset2]) / (dev.grid.hz * dev.grid.hz);
}
__device__  double dz2_decrease(unsigned int l, double* f) {
	return (2.0 * f[l] - 5.0 * f[l - dev.grid.offset2] + 4.0 * f[l - 2 * dev.grid.offset2] - f[l - 3 * dev.grid.offset2]) / (dev.grid.hz * dev.grid.hz);
}



__device__ double d2xy(unsigned int l, double* f)
{
	return (f[l + 1 + dev.grid.offset] + f[l - 1 - dev.grid.offset] - f[l + 1 - dev.grid.offset] - f[l - 1 + dev.grid.offset]) / (4.0 * dev.grid.hx * dev.grid.hy);
}

__device__ double d2xz(unsigned int l, double* f)
{
	return (f[l + 1 + dev.grid.offset2] + f[l - 1 - dev.grid.offset2] - f[l + 1 - dev.grid.offset2] - f[l - 1 + dev.grid.offset2]) / (4.0 * dev.grid.hx * dev.grid.hz);
}

__device__ double d2yz(unsigned int l, double* f)
{
	return (f[l + dev.grid.offset + dev.grid.offset2] + f[l - dev.grid.offset - dev.grid.offset2] - f[l + dev.grid.offset - dev.grid.offset2] - f[l - dev.grid.offset + dev.grid.offset2]) / (4.0 * dev.grid.hy * dev.grid.hz);
}


__device__ double VgradF(unsigned int l, double* f, double* vx, double* vy)
{
	return (vx[l] * dx1(l, f) + vy[l] * dy1(l, f));
}

__device__ double VgradF(unsigned int l, double* f, double* vx, double* vy, double* vz)
{
	return (vx[l] * dx1(l, f) + vy[l] * dy1(l, f) + vz[l] * dz1(l, f));
}


#endif // DERIV_H