#pragma once
#include <algorithm>
#include <stdexcept>
#include "diagnostics.h"
#include <iostream>

inline void solver_SOR(double* f, double* bb, int NN, SparseMatrix& SM, double omega, RhoEstimator *rho = nullptr)
{
	if (!(omega > 0.0 && omega < 2.0))
		throw std::invalid_argument("SOR requires 0 < omega < 2");

	const double eps_iter = 1e-6;
	int kmax = 100000;
	int kmin = 3;

	if (rho) rho->reset();

	const double r0 = residual_norm(f, bb, NN, SM);
	if (rho) rho->add(r0);
	if (r0 <= eps_iter) return;

	double r = r0;
	double residual_tol = eps_iter * (std::max)(1.0, r0);


	int k = 0;
	for (k = 0; k < kmax; k++)
	{
		double s = 0;
		for (int j = 0; j < NN; j++)
		{
			s = SM.line(j, f);
			const double diagonal = SM.get_element(j, j);
			if (diagonal == 0.0)
				throw std::domain_error("Gauss-Seidel and SOR require a nonzero diagonal to iterate");
			f[j] += omega * (bb[j] - s) / diagonal;
		}

		//for (int j = 0; j <= NN; j++)
		//	f0[j] = f[j];

		r = residual_norm(f, bb, NN, SM);
		if (rho) rho->add(r);

		if (r <= residual_tol && k >= kmin)
			break;

		if (r > 1e+6) break;
		//cout << k << " " << r << endl;
	}
	
	//std::cout << k << " " << r << std::endl; 
}

inline void solver_Gauss_Seidel(double* f, double* bb, int NN, SparseMatrix& SM, RhoEstimator *rho = nullptr)
{
	solver_SOR(f, bb, NN, SM, 1.0, rho);
}
