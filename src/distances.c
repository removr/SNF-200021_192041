/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 * Provides the implementation the distance calculations of wavelet supports
 *
 */

#include <math.h>
#include "distances.h"

double getDist(double *c1, double *c2);

double getSingDist(double *cs, double *xs, unsigned int len, double *csp);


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
double getDist(double *c1, double *c2) {
	double d1, d2;

	d1 = c2[0] - c1[1]; /* if c2 is on the right-hand side */
	d2 = c1[0] - c2[1]; /* if c1 is on the right-hand side */

	if(d1 <= 0.0 && d2 <= 0.0) { return 0.0;} /* overlap */
	else if(d1 == 0.0 || d2 == 0.0) {return 0.0;} /* touch each other */
	else if(d1 < 0) {return d2;}
	else {return d1;}
}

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
double getSingDist(double *cs, double *xs, unsigned int len, double *csp) {
	double dist = getDist(cs, csp);

	if(dist > 0) {return dist;}

	double dp, d;
	unsigned int j;

	d = 1.0; /* diameter of the interval */

	for(j = 0; j < len; j++) {
		if(csp[0] < xs[j] && xs[j] < csp[1]) {return 0.0;} /* singular point within csp */

		dp = fabs(csp[0] - xs[j]);
		if(dp < d) {d = dp;}

		dp = fabs(csp[1] - xs[j]);
		if(dp < d) {d = dp;}
	}

	return d;
}

