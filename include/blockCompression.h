/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Provides the header file for the matrix compression
 *
 */

#ifndef BLOCKCOMPRESSION_H__
#define BLOCKCOMPRESSION_H__

#ifdef __cplusplus
extern "C" {
#endif

#include <string.h>
#include "multiindex.h"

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
void firstCompressBlock(double *block, double *Bs, double beta, multiindex j, multiindex jp);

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
void secondCompressBlock(double *block, double *Bs, double beta, multiindex j, multiindex jp);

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
void determineMinMax(unsigned int j, unsigned int jp, bool *maxIsPrime, unsigned int *minimum, unsigned int *maximum);

#ifdef __cplusplus
}
#endif

#endif /* blockCompression.h */

