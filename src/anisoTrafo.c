/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 * Provides the implementation of the anisotropic wavelet transform
 *
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "anisoTrafo.h"
#include "mask.h"

/*
 * Input: 
 * 		a: 		signal a of size 4^J
 * 		J: 		natural number
 * 		j0: 	minimal level
 * 		inds: 	list of all multiindices
 * 		T:		wavelet masks
 * 		L:		scaling function masks
 */
void anisotropicWaveletTrafo(double *a, unsigned int J, unsigned int j0, multiindex *inds,\
	   sparse *T, sparse *L) {
	/* initialise the resulting pointer */
	unsigned long N = T[J-1].n * T[J-1].n;

	/* create a temporary pointer */
	double *temporaryValues;
	temporaryValues = (double*) malloc(N*sizeof(double));
	memcpy(temporaryValues, a, N*sizeof(double));
	memset(a, 0, N*sizeof(double));

	/* wavelet transform */
	unsigned long k, l, s, t; /* running indices */
	int j;
	int i;
	unsigned long Nfine;
	unsigned int m, mws, msw;
	double *ss, *sw, *ws, *swtmp, *wstmp;

	ss = (double*) malloc(L[J-1].m*L[J-1].m*sizeof(double));
	ws = (double*) malloc(T[J-1].m*L[J-1].m*sizeof(double));
	sw = (double*) malloc(L[J-1].m*T[J-1].m*sizeof(double));

	memset(ss, 0, L[J-1].m*L[J-1].m*sizeof(double));
	memset(ws, 0, T[J-1].m*L[J-1].m*sizeof(double));
	memset(sw, 0, L[J-1].m*T[J-1].m*sizeof(double));

	wstmp = (double*) malloc(T[J-1].m*L[J-2].m*sizeof(double));
	swtmp = (double*) malloc(L[J-2].m*T[J-1].m*sizeof(double));

	memset(wstmp, 0, T[J-1].m*L[J-2].m*sizeof(double));
	memset(swtmp, 0, L[J-2].m*T[J-1].m*sizeof(double));


	double halfsqrt2 = 0.5*sqrt(2);

	for(j = J; j > j0; j--) {
		Nfine = T[j-1].n;
		m = getM(j, j);

		/* first, we proceed as in the isotropic way, i.e., split into ss, sw, ws, and ww */

		/* Scaling times scaling: phi * phi */
		/* scale with 0.5 */
		for(k = 0; k < L[j-1].m; k++) {
			for(l = 0; l < L[j-1].m; l++) {
				for(s = 0; s < L[j-1].row_number[k]; s++) {
					for(t = 0; t < L[j-1].row_number[l]; t++) {
						ss[k*L[j-1].m + l] += 0.5 * \
							L[j-1].value[k][s] * L[j-1].value[l][t] * \
							temporaryValues[Nfine*L[j-1].index[k][s] + L[j-1].index[l][t]];
					}
				}
			}
		}

		/* Wavelet times scaling: psi*phi */
		/* scale with sqrt(2)/2 */
		for(k = 0; k < L[j-1].m; k++) {
			for(l = 0; l < T[j-1].m; l++) {
				for(s = 0; s < L[j-1].row_number[k]; s++) {
					for(t = 0; t < T[j-1].row_number[l]; t++) {
						ws[k*T[j-1].m + l] += halfsqrt2 * \
							L[j-1].value[k][s] * T[j-1].value[l][t] * \
							temporaryValues[Nfine*L[j-1].index[k][s] + T[j-1].index[l][t]]; 
					}
				}
			}
		}

		/* Scaling times wavelet: phi*psi */
		/* scale with sqrt(2)/2 */
		for(k = 0; k < T[j-1].m; k++) {
			for(l = 0; l < L[j-1].m; l++) {
				for(s = 0; s < T[j-1].row_number[k]; s++) {
					for(t = 0; t < L[j-1].row_number[l]; t++) {
						sw[k*L[j-1].m + l] += halfsqrt2 * \
							T[j-1].value[k][s] * L[j-1].value[l][t] * \
							temporaryValues[Nfine*T[j-1].index[k][s] + L[j-1].index[l][t]];
					}
				}
			}
		}

		/* insert the wavelets directly into the output array */
		/* scale with 1.0 */
		for(k = 0; k < T[j-1].m; k++) {
			for(l = 0; l < T[j-1].m; l++) {
				for(s = 0; s < T[j-1].row_number[k]; s++) {
					for(t = 0; t < T[j-1].row_number[l]; t++) {
						a[inds[m].start + k*T[j-1].m + l] += \
							T[j-1].value[k][s] * T[j-1].value[l][t] * \
							temporaryValues[Nfine*T[j-1].index[k][s] + T[j-1].index[l][t]];
					}
				}
			}
		}

		/* now, we transform ss and ws further until we get to the coarsest level */
		if(j == j0+1) { /* reachted lowest level, just copy ss, sw, and ws */
			memcpy(a, ss, inds[0].size*sizeof(double));
			memcpy(&a[inds[1].start], ws, inds[1].size*sizeof(double));
			memcpy(&a[inds[2].start], sw, inds[2].size*sizeof(double));
			break;
		}

		for(i = j-1; i >= j0; i--) {
			mws = getM(j, i);
			msw = getM(i, j);
			if(i == j0) { /* reached the end of the loop */
				memcpy(&a[inds[mws].start], ws, T[j-1].m*L[i].m*sizeof(double));
				memcpy(&a[inds[msw].start], sw, L[i].m*T[j-1].m*sizeof(double));

				memset(ws, 0, T[j-1].m*L[j-1].m*sizeof(double));
				memset(sw, 0, L[j-1].m*T[j-1].m*sizeof(double));
				break;
			}


			/* ws has size T[j-1].m * L[i].m */

			/* wavelet tensor scaling on the level (j, i-1) */
			for(k = 0; k < L[i-1].m; k++) {
				for(l = 0; l < T[j-1].m; l++) {
					for(s = 0; s < L[i-1].row_number[k]; s++) {
						wstmp[k*T[j-1].m + l] += halfsqrt2 * L[i-1].value[k][s] * \
							ws[L[i-1].index[k][s]*T[j-1].m + l];
					}
				}
			}

			/* wavelet tensor wavelet on the level (j, i) */
			/* copy directly to a */
			for(k = 0; k < T[i-1].m; k++) {
				for(l = 0; l < T[j-1].m; l++) {
					for(s = 0; s < T[i-1].row_number[k]; s++) {
						a[inds[mws].start + k*T[j-1].m + l] += T[i-1].value[k][s] * \
							ws[T[i-1].index[k][s]*T[j-1].m + l];
					}
				}
			}


			/* sw has size L[i].m * T[j-1].m */

			/* scaling tensor wavelet on the level (i-1, j) */
			for(k = 0; k < T[j-1].m; k++) {
				for(l = 0; l < L[i-1].m; l++) {
					for(t = 0; t < L[i-1].row_number[l]; t++) {
						swtmp[k*L[i-1].m + l] += halfsqrt2 * L[i-1].value[l][t] * \
							sw[k*L[i].m + L[i-1].index[l][t]];
					}
				}
			}

			/* wavelet tensor wavelet on the level (i, j) */
			/* copy directly to a */
			for(k = 0; k < T[j-1].m; k++) {
				for(l = 0; l < T[i-1].m; l++) {
					for(t = 0; t < T[i-1].row_number[l]; t++) {
						a[inds[msw].start + k*T[i-1].m + l] += T[i-1].value[l][t] * \
							sw[k*L[i].m + T[i-1].index[l][t]];
					}
				}
			}

			/* copy swtmp to sw, wstmp to ws */
			memcpy(ws, wstmp, T[j-1].m*L[i-1].m*sizeof(double));
			memcpy(sw, swtmp, L[i-1].m*T[j-1].m*sizeof(double));

			memset(wstmp, 0, T[j-1].m*L[i-1].m*sizeof(double));
			memset(swtmp, 0, L[i-1].m*T[j-1].m*sizeof(double));
		}

		/* copy the memory in ss to the temporary values */
		memcpy(temporaryValues, ss, L[j-1].m*L[j-1].m*sizeof(double));

		memset(ss, 0, L[j-1].m*L[j-1].m*sizeof(double));
		memset(ws, 0, T[j-1].m*L[j-1].m*sizeof(double));
		memset(sw, 0, L[j-1].m*T[j-1].m*sizeof(double));

	}


	free(temporaryValues);
	free(ss);
	free(sw);
	free(ws);
	free(swtmp);
	free(wstmp);
}

