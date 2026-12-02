/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 * Provides the header file for the coordinates of the support of a wavelet
 *
 */

#ifndef COORDINATES_H__
#define COORDINATES_H__

#ifdef __cplusplus
extern "C" {
#endif

#include <string.h>

/*
 * Calculates the limits of the support of a univariate wavelet psi_{j, k} 
 * on the real line.
 *
 * Input:
 * 		cs: 	pointer, set to [min(supp psi_{j, k}), max(supp psi_{j, k})]
 * 		j:		level of the wavelet
 * 		k:		location of the wavelet
 */
void getCoordinates(double *cs, unsigned int j, unsigned long k);

/*
 * Calculates the singular support of a univariate wavelet psi_{j, k} 
 * on the real line.
 *
 * Input:
 * 		cs: 	pointer, set to [x0, ..., x_{len-1}] where psi_{j, k} is not smooth
 * 		j:		level of the wavelet
 * 		k:		location of the wavelet
 */
void getSingularCoordinates(double *xs, unsigned int j, unsigned long k, unsigned int *len);

/*
 * Returns the maximal number of singular points of a wavelet
 */
unsigned int getMaxSingularLen();

#ifdef __cplusplus
}
#endif

#endif /* coordinates.h */

