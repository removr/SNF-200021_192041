/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Discrete anisotropic wavelet transform of the columns of a matrix
 *
 * B = anisoKon(A, J)
 *
 * Input:
 * 		A: array of size 2^(2J) x n
 *		J: natural number
 * 
 *	Output:
 *		b: matrix of size 2^(2J) x n
 * 
 */

#include <stdlib.h>
#include <string.h>

#include <Eigen/Dense>

#include <pybind11/pybind11.h>
#include <pybind11/eigen.h>

#include "anisoTrafo.h"
#include "multiindex.h"
#include "mask.h"

namespace py = pybind11;

extern "C" {
	Eigen::MatrixXd anisoKon(const Eigen::Ref<const Eigen::MatrixXd> &A, unsigned int J) {
		// get a pointer to A
		double *A_ptr = (double*) A.data();

		unsigned int j0 = 0; /* minimal level */

		unsigned long m, n; /* matrix dimensions */

		// get the size of A
		m = (unsigned long) A.rows();
		n = (unsigned long) A.cols();

		sparse *T, *L;
		T = (sparse*) malloc(J*sizeof(sparse));
		L = (sparse*) malloc(J*sizeof(sparse));

		unsigned int j;
		for(j = 1; j <= J; j++) {
			dwt_mask(&T[j-1], &L[j-1], j);
		}

		multiindex *inds = assembleAllMultiindices(J);

		// allocate the output
		Eigen::MatrixXd B(m, n);
		double *B_ptr = B.data();

		for(j = 0; j < n; j++) {
			memcpy(&B_ptr[j*m], &A_ptr[j*m], m*sizeof(double));
			anisotropicWaveletTrafo(&B_ptr[j*m], J, j0, inds, T, L);
		}

		for(j = 0; j < J; j++) {
			free_sparse(&T[j]);
			free_sparse(&L[j]);
		}

		free(T);
		free(L);

		return B;
	}
}

PYBIND11_MODULE(awTransform, m) {
	m.doc() = "Python bindings for anisotropic wavelet routines";
	m.def("anisoKon", &anisoKon, "Transforms the columns of a matrix");
}

