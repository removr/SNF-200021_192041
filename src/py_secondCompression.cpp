/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * 5/3 and second compression of a matrix block
 *
 * B = secondCompression(A, Bs, beta, j, jp)
 *
 * Input:
 * 		A: 		wavelet Galerkin matrix block
 *		Bs: 	cutoff parameters Ex, Ey, Fx, Fy
 *		beta: 	bandwidth parameter
 *		j: 		row multiindex of the block
 *		jp:		column multiindex of the block
 *
 *	Output:
 *		B: 		5/3 and second compressed matrix block
 * 
 * Consult: 
 * 		H. Harbrecht and R. von Rickenbach. Compression of boundary
 * 		integral operator matrices discretized by anisotropic wavelet bases.
 * 		Numer. Math. 156, pp. 853-899, 2024.
 *
 * 		R. von Rickenbach. Adaptive Boundary Element Methods Using Anisotropic
 * 		Wavelets. PhD thesis, Universitaet Basel, 2026.
 */

#include <stdlib.h>
#include <string.h>

#include <Eigen/Dense>

#include <pybind11/pybind11.h>
#include <pybind11/eigen.h>

#include "blockCompression.h"

namespace py = pybind11;

extern "C" {
	Eigen::MatrixXd secondCompression(\
			const Eigen::Ref<const Eigen::MatrixXd> &A,\
			const Eigen::Ref<const Eigen::VectorXd> &Bparams,\
			double beta,\
			const Eigen::Ref<const Eigen::VectorXd> &j,\
			const Eigen::Ref<const Eigen::VectorXd> &jp
			) {

		double *Bs = (double*) Bparams.data();

		unsigned int j1, j2, j1p, j2p;

		j1 = (unsigned int) j.data()[0];
		j2 = (unsigned int) j.data()[1];
		j1p = (unsigned int) jp.data()[0];
		j2p = (unsigned int) jp.data()[1];

		unsigned long m = (unsigned long) A.rows();
		unsigned long n = (unsigned long) A.cols();

		Eigen::MatrixXd B(m, n);
		double *block = (double*) B.data();

		multiindex j_ind = assembleMultiindex(j1, j2);
		multiindex jp_ind = assembleMultiindex(j1p, j2p);

		memcpy(block, A.data(), n*m*sizeof(double));
		secondCompressBlock(block, Bs, beta, j_ind, jp_ind);

		return B;
	}
}

// wrapper for pybind
void init_secondCompression(py::module_ &m) {
	m.def("secondCompression", &secondCompression, "Second Compression Routine");
}

