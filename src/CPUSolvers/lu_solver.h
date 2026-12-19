#pragma once

#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>
#include "../FromOuterSparse/SparseMatrix.h"

// Плотное LU-разложение для небольших систем с постоянной матрицей.
class LUDecomposition
{
	int NN;
	std::vector<std::vector<double>> LU;
	std::vector<int> pivots;

public:
	LUDecomposition(int n, const SparseMatrix& SM)
		: NN(n), LU(n, std::vector<double>(n)), pivots(n)
	{
		for (int i = 0; i < NN; ++i)
			for (int p = SM.row[i]; p < SM.row[i + 1]; ++p)
				LU[i][SM.col[p]] += SM.val[p];

		// PA = LU. Под диагональю храним множители L, на диагонали и выше — U.
		for (int k = 0; k < NN; ++k)
		{
			int pivot = k;
			for (int i = k + 1; i < NN; ++i)
				if (std::abs(LU[i][k]) > std::abs(LU[pivot][k]))
					pivot = i;

			if (LU[pivot][k] == 0.0)
				throw std::domain_error("LU decomposition: singular matrix");

			std::swap(LU[k], LU[pivot]);
			pivots[k] = pivot;

			for (int i = k + 1; i < NN; ++i)
			{
				if (LU[i][k] == 0.0) continue;
				LU[i][k] /= LU[k][k];
				for (int j = k + 1; j < NN; ++j)
					LU[i][j] -= LU[i][k] * LU[k][j];
			}
		}
	}

	void solve(double* f, const double* bb) const
	{
		for (int i = 0; i < NN; ++i)
			f[i] = bb[i];

		// Применяем к правой части перестановки строк в том же порядке.
		for (int k = 0; k < NN; ++k)
			std::swap(f[k], f[pivots[k]]);

		// Ly = Pb
		for (int i = 0; i < NN; ++i)
			for (int j = 0; j < i; ++j)
				f[i] -= LU[i][j] * f[j];

		// Ux = y
		for (int i = NN - 1; i >= 0; --i)
		{
			for (int j = i + 1; j < NN; ++j)
				f[i] -= LU[i][j] * f[j];
			f[i] /= LU[i][i];
		}
	}
};

inline void solver_LU(double* f, const double* bb, int NN, const SparseMatrix& SM)
{
	LUDecomposition(NN, SM).solve(f, bb);
}
