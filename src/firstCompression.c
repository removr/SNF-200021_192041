/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * First and 4/3 compression of a matrix block
 *
 * B = firstCompression(A, Bs, beta, j, jp)
 *
 * Input:
 * 		A: 		wavelet Galerkin matrix block
 *		Bs: 	cutoff parameters B, Dx, Dy
 *		beta: 	bandwidth parameter
 *		j: 		row multiindex of the block
 *		jp:		column multiindex of the block
 *
 *	Output:
 *		B: 		first and 4/3 compressed matrix block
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
#include "mex.h"
#include "blockCompression.h"

#define A_IN	prhs[0]
#define B_IN	prhs[1]
#define AP_IN	prhs[2]
#define J_IN	prhs[3]
#define JP_IN	prhs[4]

#define A_OUT	plhs[0]

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
	double *block, *Bs, beta;
	unsigned int j1, j2, j1p, j2p;

	if(nrhs != 5) {
		mexErrMsgTxt("firstCompression requires five input arguments: \n \
		==> B = firstCompression(A, Bs, beta, j, jp)");
	}

	j1 = (unsigned int) (mxGetPr(J_IN))[0];
	j2 = (unsigned int) (mxGetPr(J_IN))[1];
	j1p = (unsigned int) (mxGetPr(JP_IN))[0];
	j2p = (unsigned int) (mxGetPr(JP_IN))[1];
	beta = mxGetPr(AP_IN)[0];
	Bs = (mxGetPr(B_IN));

	unsigned int n = mxGetN(A_IN);
	unsigned int m = mxGetM(A_IN);

	A_OUT = mxCreateDoubleMatrix(m, n, mxREAL);
	block = mxGetPr(A_OUT);

	multiindex j = assembleMultiindex(j1, j2);
	multiindex jp = assembleMultiindex(j1p, j2p);

	memcpy(block, mxGetPr(A_IN), n*m*sizeof(double));
	firstCompressBlock(block, Bs, beta, j, jp);

}

