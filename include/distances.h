/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 * Provides the header file for the distance calculations of wavelet supports
 *
 */

#ifndef DISTANCES_H__
#define DISTANCES_H__

#ifdef __cplusplus
extern "C" {
#endif

#include <string.h>

/*
 * Calculates the distances between two supports.
 *
 * Input:
 * 		c1: limits of the support of the first wavelet
 * 		c2: limits of the support of the second wavelet
 *
 * 	Output:
 * 		distance
 */
double getDist(double *c1, double *c2);

/*
 * Calculates the distance between the support of a small wavelet and the
 * singular support of a large wavelet
 *
 * Input:
 * 		cs: limits of the support of the large wavelet
 * 		xs: singular points of the large wavelet
 * 		len: length of xs, number of singular points
 * 		csp: limits of the support of the small wavelet
 *
 * 	Output:
 * 		minimal distance between xs and csp
 */
double getSingDist(double *cs, double *xs, unsigned int len, double *csp);

#ifdef __cplusplus
}
#endif

#endif /* distances.h */

