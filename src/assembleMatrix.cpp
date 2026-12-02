/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Provides a routine to calculate the single layer matrix on the unit square.
 * May be run with BEMBEL, https://temf.github.io/bembel/
 *
 */

#include <Bembel/AnsatzSpace>
#include <Bembel/Geometry>
#include <Bembel/Laplace>
#include <Eigen/Dense>
#include <iostream>
#include "mex.h"

#define J_IN prhs[0]

#define A_OUT plhs[0]

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
	using namespace Bembel;
	using namespace Eigen;

	const int J = (int) (mxGetPr(J_IN))[0];
	unsigned long long N = (1 << J)*(1 << J);

	A_OUT = mxCreateDoubleMatrix(N, N, mxREAL);
	double *A = mxGetPr(A_OUT);

	// Build ansatz space 
	Geometry geometry("square_screen.dat");
	AnsatzSpace<LaplaceSingleLayerOperator> ansatz_space(geometry, J, 0);

	// Assemble system matrix 
	DiscreteOperator<MatrixXd, LaplaceSingleLayerOperator> disc_op(ansatz_space);
	disc_op.compute();

	// copy memory
	memcpy(A, disc_op.get_discrete_operator().data(), N*N*sizeof(double));
}

