/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Assembles the multiindices with sizes and starting positions up to level J
 *
 * [js, sizes, starts] = getJs(J)
 *
 * Input:
 * 		J: 			maximal level
 *
 *	Output:
 *		js: 		(2 x (J+1)^2) matrix containing the levels in a levelwise lexicographic order
 *		sizes:		number of wavelets of level js(:, l) at position l
 *		starts:		index of psi_{js(:, l), 0} at position l
 */

#include <stdlib.h>
#include <string.h>
#include "mex.h"
#include "multiindex.h"

#define J_IN		prhs[0]
#define JS_OUT		plhs[0]
#define SIZE_OUT	plhs[1]
#define START_OUT	plhs[2]

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
	unsigned int J;

	if(nrhs != 1) {
		mexErrMsgTxt("getJs requires one input argument: \n \
		==> [js, sizes, starts] = getJs(J)");
	}
	if(nlhs != 3) {
			mexErrMsgTxt("getJs requires three output arguments: \n \
			==> [js, sizes, starts] = getJs(J)");
		}

	J = (unsigned int) (mxGetPr(J_IN))[0];

	multiindex* inds = assembleAllMultiindices(J);

	unsigned int M = (J+1)*(J+1);

	JS_OUT = mxCreateDoubleMatrix(2, M, mxREAL);
	SIZE_OUT = mxCreateDoubleMatrix(1, M, mxREAL);
	START_OUT = mxCreateDoubleMatrix(1, M, mxREAL);

	double *js, *sizes, *starts;
	js = mxGetPr(JS_OUT);
	sizes = mxGetPr(SIZE_OUT);
	starts = mxGetPr(START_OUT);

	unsigned int k;
	for(k = 0; k < M; k++) {
		js[2*k] = inds[k].j1;
		js[2*k+1] = inds[k].j2;

		sizes[k] = inds[k].size;
		starts[k] = inds[k].start;
	}

	free(inds);
}

