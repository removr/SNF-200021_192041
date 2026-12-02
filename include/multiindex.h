/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Provides the header file for the multiindices
 *
 */

#ifndef MULTIINDEX_H__
#define MULTIINDEX_H__

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Defines a Multiindex j = (j1, j2) with the additional properties of
 * 		start: 		starting index
 * 		size_x: 	number of wavelets of level j1
 * 		size_y: 	number of wavelets of level j2
 * 		size:		number of wavelets of level (j1, j2)
 */
typedef struct {
	unsigned int j1; /* Refinement level in the first coordinate */
	unsigned int j2; /* Refinement level in the second coordinate */
	unsigned long start; /* start index */
	unsigned int size_x;
	unsigned int size_y;
	unsigned long size; /* Size of the block (j1, j2) */
} multiindex;

/*
 * Returns the multiindex at position m (levelwise lexicographic order)
 */
multiindex getMultiindex(unsigned int m);

/*
 * Returns the levelwise lexicographic position of a multiindex (j1, j2)
 */
unsigned int getM(unsigned int j1, unsigned int j2);

/*
 * Assembles the struct for corresponding to a multiindex (j1, j2)
 */
multiindex assembleMultiindex(unsigned int j1, unsigned int j2);

/*
 * Returns max(j1, j2)
 */
unsigned int inftyNorm(multiindex ind);

/*
 * Returns j1 + j2
 */
unsigned int oneNorm(multiindex ind);

/*
 * Assembles all multiindices in the levelwise lexicographic order
 * [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (2, 1), (0, 2), (1, 2), (2, 2), ...
 * 	(J, 0), (J, 1), ..., (J, J-1), (0, J), (1, J), ..., (J, J)]
 */
multiindex* assembleAllMultiindices(unsigned int J);

#ifdef __cplusplus
}
#endif

#endif /* multiindex.h */

