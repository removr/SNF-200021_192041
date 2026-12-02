/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Provides the implementation of the multiindices
 *
 */

#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include "multiindex.h"

multiindex getMultiindex(unsigned int m);

unsigned int getM(unsigned int j1, unsigned int j2);

multiindex assembleMultiindex(unsigned int j1, unsigned int j2);

multiindex* assembleAllMultiindices(unsigned int J);

unsigned int max(unsigned int j1, unsigned int j2);

/*
 * Returns the multiindex at position m (levelwise lexicographic order)
 */
multiindex getMultiindex(unsigned int m) {
	unsigned int j_infty = sqrt(m);
	unsigned int j1, j2;

	if(m < j_infty*(j_infty + 1)) {
		j1 = m - j_infty*j_infty;
		j2 = j_infty;
	} else {
		j1 = j_infty;
		j2 = m - j_infty*(j_infty + 1);
	}

	/* Invert as WS comes now before SW */
	return assembleMultiindex(j2, j1);
}

/*
 * Returns the levelwise lexicographic position of a multiindex (j1, j2)
 */
unsigned int getM(unsigned int j1, unsigned int j2) {
	if(j1 > j2) {
		return j1*j1 + j2;
	} else {
		return j2*(j2 + 1) + j1;
	}
}

/*
 * Assembles the struct for corresponding to a multiindex (j1, j2)
 */
multiindex assembleMultiindex(unsigned int j1, unsigned int j2) {
	multiindex ind;
	ind.j1 = j1;
	ind.j2 = j2;

	if (j1 == 0) {ind.size_x = 1;}
	else {ind.size_x = (1 << (j1-1));}

	if(j2 == 0) {ind.size_y = 1;}
	else {ind.size_y = (1 << (j2-1));}

	ind.size = ind.size_x * ind.size_y;

	return ind;
}

/*
 * Assembles all multiindices in the levelwise lexicographic order
 * [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (2, 1), (0, 2), (1, 2), (2, 2), ...
 * 	(J, 0), (J, 1), ..., (J, J-1), (0, J), (1, J), ..., (J, J)]
 */
multiindex* assembleAllMultiindices(unsigned int J) {
	unsigned int M = (J+1)*(J+1);
	multiindex* inds;
	inds = (multiindex*) malloc(M*sizeof(multiindex));

	unsigned int m;
	unsigned int start = 0;
	for(m = 0; m < M; m++) {
		inds[m] = getMultiindex(m);
		inds[m].start = start;
		start += inds[m].size;
	}

	return inds;
}

/*
 * Returns max(j1, j2)
 */
unsigned int inftyNorm(multiindex ind) {
	if(ind.j1 == 0) return ind.j2;
	else if (ind.j2 == 0) return ind.j1;
	else return max(ind.j1, ind.j2);
}

/*
 * Returns j1 + j2
 */
unsigned int oneNorm(multiindex ind) {
	return ind.j1 + ind.j2;
}

/*
 * Returns max(j1, j2)
 */
unsigned int max(unsigned int j1, unsigned int j2) {
	if(j1 > j2) return j1;
	else return j2;
}

