/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 * Provides the header file for the anisotropic wavelet transform
 *
 */

#ifndef ANISOTRAFO_H__
#define ANISOTRAFO_H__

#ifdef __cplusplus
extern "C" {
#endif

#include "multiindex.h"
#include "sparse.h"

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
		sparse *T, sparse *L);

#ifdef __cplusplus
}
#endif

#endif /* anisoTrafo.h */

