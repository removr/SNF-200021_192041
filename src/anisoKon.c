/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Discrete anisotropic wavelet transform of the columns of a matrix
 *
 * b = anisoKon(a, J)
 *
 * Input:
 * 		a: matrix of size 2^(2J) x n
 *		J: natural number
 *
 *	Output:
 *		b: matrix of size 2^(2J) x n
 * 
 */

#include <stdlib.h>
#include <string.h>

#include "mex.h"
#include "anisoTrafo.h"
#include "multiindex.h"
#include "mask.h"

#define A_IN	prhs[0]
#define J_IN	prhs[1]
#define B_OUT	plhs[0]

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
	unsigned int J;
	unsigned int j0 = 0; /* minimal level */

	unsigned long m, n; /* matrix dimensions */
	double *a, *b;

	if(nrhs != 2) {
		mexErrMsgTxt("anisoKon requires two input arguments: \n \
				==> b = anisoKon(a, J).");
	}

	J = (unsigned int) (mxGetPr(J_IN))[0];

	a = mxGetPr(A_IN);
	m = mxGetM(A_IN);
	n = mxGetN(A_IN);

	B_OUT = mxCreateDoubleMatrix(m, n, mxREAL);
	b = mxGetPr(B_OUT);

	sparse *T, *L;
	T = (sparse*) malloc(J*sizeof(sparse));
	L = (sparse*) malloc(J*sizeof(sparse));

	unsigned int j;
	for(j = 1; j <= J; j++) {
		dwt_mask(&T[j-1], &L[j-1], j);
	}

	multiindex *inds = assembleAllMultiindices(J);


	for(j = 0; j < n; j++) {
		memcpy(&b[j*m], &a[j*m], m*sizeof(double));
		anisotropicWaveletTrafo(&b[j*m], J, j0, inds, T, L);
	}

	for(j = 0; j < J; j++) {
		free_sparse(&T[j]);
		free_sparse(&L[j]);
	}

	free(T);
	free(L);
}

