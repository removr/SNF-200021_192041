/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 * Provides the implementation of the coordinates of the support of a piecewise
 * constant wavelet with three vanishing moments
 *
 */

#include <math.h>
#include "coordinates.h"

void getCoordinates(double *cs, unsigned int j, unsigned long k);

void getSingularCoordinates(double *xs, unsigned int j, unsigned long k, unsigned int *len);

unsigned int getMaxSingularLen();

/*
 * Calculates the limits of the support of a univariate wavelet psi_{j, k} 
 * on the real line.
 *
 * Input:
 * 		cs: 	pointer, set to [min(supp psi_{j, k}), max(supp psi_{j, k})]
 * 		j:		level of the wavelet
 * 		k:		location of the wavelet
 */
void getCoordinates(double *cs, unsigned int j, unsigned long k) {
	double h;

	if(j <= 1) { /* Scaling Function or Haar wavelet on Level 1 */
		cs[0] = 0.0;
		cs[1] = 1.0;

	} else if(j == 2) { /* Haar wavelet on Level 2 */
		cs[0] = k*0.5;
		cs[1] = (k+1)*0.5;

	} else { /* Wavelet with three vanishing moments */
		h = 1.0/(1 << j);

		if(k == 0) { /* left boundary wavelet */
			cs[0] = 0.0;
			cs[1] = 6*h;
		} else if(k == (1 << (j-1))-1) { /* right boundary wavelet */
			cs[0] = 1.0 - 6*h;
			cs[1] = 1.0;
		} else { /* stationary wavelet */
			cs[0] = 2*(k-1)*h;
			cs[1] = 2*(k+2)*h;
		}
	}
}

/*
 * Calculates the singular support of a univariate wavelet psi_{j, k} 
 * on the real line.
 *
 * Input:
 * 		cs: 	pointer, set to [x0, ..., x_{len-1}] where psi_{j, k} is not smooth
 * 		j:		level of the wavelet
 * 		k:		location of the wavelet
 */
void getSingularCoordinates(double *xs, unsigned int j, unsigned long k, unsigned int *len) {
	double h;

	if(j == 0) { /* scaling function */
		xs[0] = 0.0;
		xs[1] = 1.0;
		(*len) = 2;
	} else if(j == 1) { /* Haar wavelet on Level 1 */
		xs[0] = 0.0;
		xs[1] = 0.5;
		xs[2] = 1.0;
		(*len) = 3;
	} else if(j == 2) { /* Haar wavelet on Level 2 */
		xs[0] = k*0.5;
		xs[1] = k*0.5 + 0.25;
		xs[2] = (k+1)*0.5;
		(*len) = 3;
	} else {
		h = 1.0/(1 << j);
		if(k == 0) { /* left boundary wavelet */
			xs[0] = 0.0;
			xs[1] = h;
			xs[2] = 2*h;
			xs[3] = 4*h;
			xs[4] = 6*h;
			(*len) = 5;
		} else if (k == (1 << (j-1))-1) { /* right boundary wavelet */
			xs[0] = 1.0 - 6*h;
			xs[1] = 1.0 - 4*h;
			xs[2] = 1.0 - 2*h;
			xs[3] = 1.0 - h;
			xs[4] = 1.0;
			(*len) = 5;
		} else { /* stationary wavelet */
			xs[0] = 2*(k-1)*h;
			xs[1] = 2*k*h;
			xs[2] = (2*k + 1)*h;
			xs[3] = 2*(k+1)*h;
			xs[4] = 2*(k+2)*h;
			(*len) = 5;
		}
	}
}

/*
 * Returns the maximal number of singular points of a wavelet
 */
unsigned int getMaxSingularLen() {
	return 5;
}

