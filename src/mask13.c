/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 * Provides the implementation of the wavelet mask for piecewise constant
 * wavelets with three vanishing moments for level J > 2 and Haar wavelets for 
 * J = 1, 2.
 *
 */
 
#include <stdlib.h>
#include "mask.h"

/*
 * Assembles the scaling functions mask.
 *
 * Input:
 * 		L: sparse  pointer, set to the scaling function mask of level J
 * 		J: level
 */
void mask_L(sparse *L, unsigned int J) {
	unsigned long n = 1 << (J-1);

	init_sparse(L, n, 2*n, 2);
	unsigned long i;
	for(i = 0; i < n; i++) {
		set_sparse(L, i, 2*i,   1.0);
		set_sparse(L, i, 2*i+1, 1.0);
	}
}

/*
 * Assembles the wavelet mask for Haar wavelets.
 *
 * Input:
 * 		T: sparse  pointer, set to the Haar wavelet mask of level J
 * 		J: level
 */
void mask_T11(sparse *T, unsigned int J) {
	unsigned long n = 1 << (J-1);

	init_sparse(T, n, 2*n, 2);
	unsigned long i;
	for(i = 0; i < n; i++) {
		set_sparse(T, i, 2*i,    1.0);
		set_sparse(T, i, 2*i+1, -1.0);
	}
}

/*
 * Assembles the wavelet mask for (1, 3) wavelets.
 *
 * Input:
 * 		T: sparse  pointer, set to the (1, 3) wavelet mask of level J
 * 		J: level
 */
void mask_T13(sparse *T, unsigned int J) {
	unsigned long n = 1 << (J-1);
	unsigned long i;

	init_sparse(T, n, 2*n, 6);

	for (i = 0; i < n; i++) {
		if (i == 0) {		/* left boundary wavelet */
			set_sparse(T, 0, 0, +0.625);
			set_sparse(T, 0, 1, -1.375);
			set_sparse(T, 0, 2, +0.5  );
			set_sparse(T, 0, 3, +0.5  );
			set_sparse(T, 0, 4, -0.125);
			set_sparse(T, 0, 5, -0.125);
		}
		else if (i < n-1) {	/* stationary wavelet */
			set_sparse(T, i, 2*i-2, -0.125);
			set_sparse(T, i, 2*i-1, -0.125);
			set_sparse(T, i, 2*i  , +1.0  );
			set_sparse(T, i, 2*i+1, -1.0  );
			set_sparse(T, i, 2*i+2, +0.125);
			set_sparse(T, i, 2*i+3, +0.125);
		}
		else if (i == n-1) {	/* right boundary wavelet */
			set_sparse(T, n-1, 2*n-6, -0.125);
			set_sparse(T, n-1, 2*n-5, -0.125);
			set_sparse(T, n-1, 2*n-4, +0.5  );
			set_sparse(T, n-1, 2*n-3, +0.5  );
			set_sparse(T, n-1, 2*n-2, -1.375);
			set_sparse(T, n-1, 2*n-1, +0.625);
		}
	}
	return;
}


/*
 *  Assembles the wavelet and scaling functions mask with (1, 3) wavelets for 
 *  J > 2 and Haar wavelets for J = 1, 2.
 *
 *  Input:
 *  	 T: 	sparse pointer, set to the wavelet mask of level J
 *  	 L: 	sparse pointer, set to the scaling mask of level J
 *  	 J: 	level
 */ 
void dwt_mask(sparse *T, sparse *L, unsigned int J) {
	if (J < 3) {mask_T11(T,J); mask_L(L,J);}
	else	   {mask_T13(T,J); mask_L(L,J);}

	return;
}

