/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Provides the implementation of the sparse structs of wavelet coefficients
 *
 */
 
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include "sparse.h"

/*
 * Search for the position of an index j in an array, e.g. in A->index[i] with binary search.
 *
 * Input:
 * 		array: array to search, e.g. A->index[i]
 * 		rn: array length, e.g. A->row_number[i]
 *
 * 	Output:
 * 		Index >= j
 */
unsigned long search_sparse(unsigned long *array, unsigned long rn, unsigned long j) {
	unsigned long mid, low, high;

	low  = 0;
	high = rn;
	while (low < high) {  
		mid = (low+high)/2;
		if (array[mid] < j)        	{ low = mid+1; }
		else if (array[mid] > j)	{ high = mid; }
		else 						{ return(mid); }
	}
	return(low);		/* low == high! */
}

/*
 * Initialises a sparse matrix.
 *
 * Input:
 * 		A: 		pointer to a sparse
 * 		m: 		number of rows
 * 		n: 		number of columns
 * 		n_max:	maximal number of nonzero entries
 */
void init_sparse(sparse *A, unsigned long m, unsigned long n, unsigned long n_max) {
	unsigned long    i;

	A->m = m;
	A->n = n;

	A->value = (double**) malloc(m*sizeof(double*));
	A->index = (unsigned long**) malloc(m*sizeof(unsigned long*));
	A->row_number = (unsigned long*) calloc(m,sizeof(unsigned long));
	A->max_row_number = (unsigned long*) malloc(m*sizeof(unsigned long));

	for (i=0; i<m; i++) {  /* 1 dummy element: guardian and buffer element */
		A->max_row_number[i] = n_max;
		A->value[i] = (double*) malloc(n_max*sizeof(double));
		A->index[i] = (unsigned long*) malloc((n_max+1)*sizeof(unsigned long));
		A->index[i][0] = n;    /* guardian element */
	}

	return;
}

/* Preparse a sparse for the insertion of a new entry.
 *
 * Input:
 * 		A: pointer to a sparse
 * 		i: row index
 * 		j: column index which needs to be moved
 */
void memmove_sparse(sparse *A, unsigned long i, unsigned long j) {
	unsigned long rn, n_max;

	rn = A->row_number[i];

	if (rn == A->max_row_number[i]) {  /* need to increase the number of elements in row i */
		n_max = rn + 10;
		A->value[i] = (double*) realloc(A->value[i],n_max*sizeof(double));
		A->index[i] = (unsigned long*) realloc(A->index[i],(n_max+1)*sizeof(unsigned long));
		A->max_row_number[i] = n_max;
	}

	memmove(&A->value[i][j+1],&A->value[i][j],(rn-j)*sizeof(double));
	memmove(&A->index[i][j+1],&A->index[i][j],(rn+1-j)*sizeof(unsigned long));
	A->row_number[i]++;
	return;
}

/* Preparse a pattern for the insertion of a new entry.
 *
 * Input:
 * 		A: pointer to a sparse
 * 		i: row index
 * 		j: column index which needs to be moved
 */
void memmove_pattern(sparse *A, unsigned long i, unsigned long j) {
	unsigned long rn, n_max;

	rn = A->row_number[i];

	if (rn == A->max_row_number[i]) {  /* need to increase the number of elements in row i */
		n_max = rn + 10;
		A->index[i] = (unsigned long*) realloc(A->index[i],(n_max+1)*sizeof(unsigned long));
		A->max_row_number[i] = n_max;
	}

	memmove(&A->index[i][j+1],&A->index[i][j],(rn+1-j)*sizeof(unsigned long));
	A->row_number[i]++;
	return;
}

/*
 * Initialises a pattern in a sparse matrix without initialising the values.
 *
 * Input:
 * 		A: 		pointer to a sparse
 * 		m: 		number of rows
 * 		n: 		number of columns
 * 		n_max:	maximal number of nonzero entries
 */
void init_pattern(sparse *A, unsigned long m, unsigned long n, unsigned long n_max) {
	unsigned long i;

	A->m = m;
	A->n = n;

	A->value = (double**) malloc(m*sizeof(double*));
	A->index = (unsigned long**) malloc(m*sizeof(unsigned long*));
	A->row_number = (unsigned long*) calloc(m,sizeof(unsigned long));
	A->max_row_number = (unsigned long*) malloc(m*sizeof(unsigned long));

	for (i=0; i<m; i++) {  /* 1 dummy element: guardian and buffer element */
		A->max_row_number[i] = n_max;
		A->index[i] = (unsigned long*) malloc((n_max+1)*sizeof(unsigned long));
		A->index[i][0] = n;    /* guardian element */
	}

	return;
}

/*
 * Frees the members of a sparse
 */
void free_sparse(sparse *A) {
	unsigned long i;

	for (i=0; i<A->m; i++)  {  
		free(A->value[i]);
		free(A->index[i]);
	}

	free(A->value);
	free(A->index);
	free(A->row_number);
	free(A->max_row_number);

	return;
}

/*
 * Adds the index (i, j) to the pattern in A
 *
 * Input:
 * 		A: pointer to a sparse
 * 		i: row index
 * 		j: column index
 */
void set_pattern(sparse *A, unsigned long i, unsigned long j) {
	unsigned long k;

	k = search_sparse(A->index[i],A->row_number[i],j);

	if (A->index[i][k] != j) {  /* entry not in sparse yet */
		memmove_pattern(A,i,k);
		A->index[i][k] = j;
	}

	return;
}

/*
 * Sets the value of A(i, j) to z. If (i, j) is not in the pattern, it is added first.
 *
 * Input:
 * 		A: pointer to a sparse
 * 		i: row index
 * 		j: column index
 * 		z: value to set
 */
void set_sparse(sparse *A, unsigned long i, unsigned long j, double z) {
	unsigned long k;

	k = search_sparse(A->index[i],A->row_number[i],j);

	if (A->index[i][k] != j) {	/* entry not in sparse yet */
		memmove_sparse(A,i,k);
		A->index[i][k] = j;
	}

	A->value[i][k] = z;
	return;
}

/*
 * Adds z to the value of A(i, j). If (i, j) is not in the pattern, it is added first.
 *
 * Input:
 * 		A: pointer to a sparse
 * 		i: row index
 * 		j: column index
 * 		z: value to add
 */
void add_sparse(sparse *A, unsigned long i, unsigned long j, double z) {
	unsigned long k;

	if (z == 0) return;

	k = search_sparse(A->index[i],A->row_number[i],j);
	if (A->index[i][k] == j) { A->value[i][k] += z; }	/* entry not in sparse yet */
	else {   											/* entry already in sparse */
		memmove_sparse(A,i,k);
		A->index[i][k] = j;
		A->value[i][k] = z;
	}
	return;
}

/* 
 * Returns the value of a sparse at position (i, j).
 */
double get_sparse(sparse *A, unsigned long i, unsigned long j) {
	unsigned long k;

	k = search_sparse(A->index[i],A->row_number[i],j);
	if (A->index[i][k] == j)	{ return(A->value[i][k]); }	/* entry not in sparse yet */
	else 						{ return(0); } 		  		/* entry already in sparse */
}

/*
 * Returns the value of nonzero elements in a sparse
 */
unsigned long non_zero(sparse *A) {
	unsigned long i, nz;

	nz = 0;
	for (i=0; i<A->m; i++) { nz += A->row_number[i]; }

	return(nz);
}

/*
 * Reduces the memory used by A by reducing the size of A->value and A->index
 */
void garbage_collect(sparse *A) {
	unsigned long i, rn;

	for (i=0; i<A->m; i++) {  
		rn = A->row_number[i];
		A->value[i] = (double*) realloc(A->value[i],rn*sizeof(double));
		A->index[i] = (unsigned long*) realloc(A->index[i],(rn+1)*sizeof(unsigned long));
		A->max_row_number[i] = rn;
	}

	return;
}

/* 
 * Clears the values of A and reduces the size of A->index
 */
void finish_pattern(sparse *A) {
	unsigned long i, rn;

	for (i=0; i<A->m; i++) {  
		rn = A->row_number[i];
		A->value[i] = (double*) calloc(rn,sizeof(double));
		A->index[i] = (unsigned long*) realloc(A->index[i],(rn+1)*sizeof(unsigned long));
		A->max_row_number[i] = rn;
	}

	return;
}

/*
 * Converts the sparse into vectors i, j, a which can be used in matlab
 *
 * Input:
 * 		ii: double pointer of length non_zero(A)
 * 		jj: double pointer of length non_zero(A)
 * 		aa: double pointer of length non_zero(A)
 * 		A:	pointer to a sparse
 */
void matlab_sparse(double *ii, double *jj, double *aa, sparse *A) {
	unsigned long i, j, ind;

	ind = 0;
	for (i=0; i<A->m; i++) {  
		for (j=0; j<A->row_number[i]; j++) {  
			ii[ind] = (double) i + 1;
			jj[ind] = (double) A->index[i][j] + 1;
			aa[ind] = A->value[i][j];
			ind++; 
		}
	}
	return;
}

