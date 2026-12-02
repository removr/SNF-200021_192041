/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 * Provides the header file for the wavelet mask
 *
 */

#ifndef MASK_H__
#define MASK_H__

#ifdef __cplusplus
extern "C" {
#endif

#include "sparse.h"

/*
 *  Assembles the wavelet and scaling functions mask with (1, 3) wavelets for 
 *  J > 2 and Haar wavelets for J = 1, 2.
 *
 *  Input:
 *  	 T: 	sparse pointer, set to the wavelet mask of level J
 *  	 L: 	sparse pointer, set to the scaling mask of level J
 *  	 J: 	level
 */ 
void dwt_mask(sparse *T, sparse *L, unsigned int J);


#ifdef __cplusplus
}
#endif

#endif /* mask.h */

