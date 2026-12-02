/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Provides the implementation of the matrix compression
 *
 */

#include <stdlib.h>
#include <stdbool.h>
#include <math.h>
#include "blockCompression.h"
#include "coordinates.h"
#include "distances.h"

void firstCompressBlock(double *block, double *Bs, double beta, multiindex j, multiindex jp);

void secondCompressBlock(double *block, double *Bs, double beta, multiindex j, multiindex jp);

void determineMinMax(unsigned int j, unsigned int jp, bool *maxIsPrime, unsigned int *minimum, unsigned int *maximum);

/*
 * First and 4/3-compression of a matrix block.
 *
 * Input:
 * 		block: 	matrix block
 * 		Bs:		cutoff parameters B, Dx, Dy
 * 		beta: 	bandwidth parameter
 * 		j: 		row multiindex
 * 		jp: 	column multiindex
 *
 * Consult: 
 * 		H. Harbrecht and R. von Rickenbach. Compression of boundary
 * 		integral operator matrices discretized by anisotropic wavelet bases.
 * 		Numer. Math. 156, pp. 853-899, 2024.
 *
 * 		R. von Rickenbach. Adaptive Boundary Element Methods Using Anisotropic
 * 		Wavelets. PhD thesis, Universitaet Basel, 2026.
 */
void firstCompressBlock(double *block, double *Bs, double beta, multiindex j, multiindex jp) {

	unsigned int K1, K2, K1p, K2p;
	/* define the limits */
	K1 = j.size_x;
	K2 = j.size_y;
	K1p = jp.size_x;
	K2p = jp.size_y;

	unsigned long counter = 0;
	unsigned int k1, k2, k1p, k2p;

	double *c, *cp, dx, dy, d;

	double two_min_x, two_min_y;
	if(j.j1 < jp.j1)	{two_min_x = 1.0/(1 << j.j1);}
	else				{two_min_x = 1.0/(1 << jp.j1);}

	if(j.j2 < jp.j2)	{two_min_y = 1.0/(1 << j.j2);}
	else				{two_min_y = 1.0/(1 << jp.j2);}

	c = (double*) malloc(4*sizeof(double)); /* coordinates of a wavelet (j, k) */
	cp = (double*) malloc(4*sizeof(double)); /* coordinates of a wavelet (jp, kp) */

	for(k2p = 0; k2p < K2p; k2p++) {
		getCoordinates(&cp[2], jp.j2, k2p);

		for(k1p = 0; k1p < K1p; k1p++) {
			getCoordinates(cp, jp.j1, k1p);

			for(k2 = 0; k2 < K2; k2++) {
				getCoordinates(&c[2], j.j2, k2);
				dy = getDist(&c[2], &cp[2]);

				for(k1 = 0; k1 < K1; k1++) {
					getCoordinates(c, j.j1, k1);
					dx = getDist(c, cp);

					d = sqrt(dx*dx + dy*dy);

					if(dx > beta*Bs[1] && dy <= beta*two_min_y) {
						block[counter] = 0.0;
					} 
					else if(dx <= beta*two_min_x && dy > beta*Bs[2]) {
						block[counter] = 0.0;
					} 
					else if(d > beta*Bs[0]) {
						block[counter] = 0.0;
					} 
					counter++;
				}
			}
		}
	}

	free(c);
	free(cp);
}

/*
 * 5/3 and second compression of a matrix block.
 *
 * Input:
 * 		block: 	matrix block
 * 		Bs:		cutoff parameters Ex, Ey, Fx, Fy
 * 		beta: 	bandwidth parameter
 * 		j: 		row multiindex
 * 		jp: 	column multiindex
 *
 * Consult: 
 * 		H. Harbrecht and R. von Rickenbach. Compression of boundary
 * 		integral operator matrices discretized by anisotropic wavelet bases.
 * 		Numer. Math. 156, pp. 853-899, 2024.
 *
 * 		R. von Rickenbach. Adaptive Boundary Element Methods Using Anisotropic
 * 		Wavelets. PhD thesis, Universitaet Basel, 2026.
 */
void secondCompressBlock(double *block, double *Bs, double beta, multiindex j, multiindex jp) {
	unsigned int K1, K2, K1p, K2p, lenx, leny;
	unsigned int min_x, max_x, min_y, max_y;
	bool maxIsPrime_x, maxIsPrime_y;

	/* define the limits */
	K1 = j.size_x;
	K2 = j.size_y;
	K1p = jp.size_x;
	K2p = jp.size_y;

	determineMinMax(j.j1, jp.j1, &maxIsPrime_x, &min_x, &max_x);
	determineMinMax(j.j2, jp.j2, &maxIsPrime_y, &min_y, &max_y);

	double two_min_x = 1.0/(1 << min_x);
	double two_min_y = 1.0/(1 << min_y);

	double two_min_tot;
	if(min_x < min_y)	{two_min_tot = two_min_x;}
	else				{two_min_tot = two_min_y;}

	unsigned long counter = 0; /* running index */
	unsigned int k1, k2, k1p, k2p; /* running indices */

	double *c, *cp, dx, dy, dpx, dpy, *xs, *ys; /* coordinates and distances */

	/* allocate the pointers */
	unsigned int maxLen = getMaxSingularLen();
	c = (double*) malloc(4*sizeof(double));
	cp = (double*) malloc(4*sizeof(double));
	xs = (double*) malloc(maxLen*sizeof(double));
	ys = (double*) malloc(maxLen*sizeof(double));

	for(k2p = 0; k2p < K2p; k2p++) {
		getCoordinates(&cp[2], jp.j2, k2p);

		for(k1p = 0; k1p < K1p; k1p++) {
			getCoordinates(cp, jp.j1, k1p);

			for(k2 = 0; k2 < K2; k2++) {
				getCoordinates(&c[2], j.j2, k2);

				/* compute the singular distance in y */
				if(maxIsPrime_y == 1) {
					getSingularCoordinates(ys, j.j2, k2, &leny);
					dpy = getSingDist(&c[2], ys, leny, &cp[2]);
				} else {
					getSingularCoordinates(ys, jp.j2, k2p, &leny);
					dpy = getSingDist(&cp[2], ys, leny, &c[2]);
				}

				for(k1 = 0; k1 < K1; k1++) {
					getCoordinates(c, j.j1, k1);

					dx = getDist(c, cp);
					dy = getDist(&c[2], &cp[2]);

					/* compute the singular distance in x */
					if(maxIsPrime_x == 1) {
						getSingularCoordinates(xs, j.j1, k1, &lenx);
						dpx = getSingDist(c, xs, lenx, cp);
					} else {
						getSingularCoordinates(xs, jp.j1, k1p, &lenx);
						dpx = getSingDist(cp, xs, lenx, c);
					}


					if(dx <= beta*two_min_x && dy <= beta*two_min_y) {
						if(dpx > beta*Bs[2] || dpy > beta*Bs[3]) {
							block[counter] = 0.0;
						}
					} else if(dx <= beta*two_min_x && dy <= beta*two_min_tot) {
						if(dpx > beta*Bs[0]) {
							block[counter] = 0.0;
						} 
					} else if(dy <= beta*two_min_y && dx <= beta*two_min_tot) {
						if(dpy > beta*Bs[1]) {
							block[counter] = 0.0;
						} 
					}

					counter++;
				}

			}
		}
	}


	free(c);
	free(cp);
	free(xs);
	free(ys);
}

/*
 * Small routine to determine the minimum and maximum of two natural numbers.
 *
 * Input:
 * 		j: 				natural number
 * 		jp: 			natural number
 * 		maxIsPrime: 	pointer, set to true if jp >= j, to false else
 * 		minimum: 		pointer, set to min(j, jp)
 * 		maximum: 		pointer, set to max(j, jp)
 */
void determineMinMax(unsigned int j, unsigned int jp, bool *maxIsPrime, unsigned int *minimum, unsigned int *maximum) {
	if(j <= jp) {
		(*maxIsPrime) = true;
		(*minimum) =  j;
		(*maximum) = jp;
	} else {
		(*maxIsPrime) = false;
		(*minimum) = jp;
		(*maximum) =  j;
	}
}

