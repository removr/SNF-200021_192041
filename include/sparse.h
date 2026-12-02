/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Provides the header file for the sparse structs of wavelet coefficients
 *
 */

#ifndef SPARSE_H__
#define SPARSE_H__

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Defines a sparse struct with
 * 		m: 					number of rows,
 * 		n: 					number of columns,
 * 		row_number: 		number of nonzero entries in column i
 * 		max_row_number: 	maximal possible number of nonzero entries per column
 * 		index: 				indices of nonzero entries
 * 		value: 				nonzero values
 */
typedef struct {  
	unsigned long m, n;
	unsigned long *row_number, *max_row_number;
	unsigned long **index;
	double **value;
}  sparse;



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
unsigned long search_sparse(unsigned long *array, unsigned long rn, unsigned long j);

/*
 * Initialises a sparse matrix.
 *
 * Input:
 * 		A: 		pointer to a sparse
 * 		m: 		number of rows
 * 		n: 		number of columns
 * 		n_max:	maximal number of nonzero entries
 */
void init_sparse(sparse *A, unsigned long m, unsigned long n, unsigned long n_max);

/*
 * Initialises a pattern in a sparse matrix without initialising the values.
 *
 * Input:
 * 		A: 		pointer to a sparse
 * 		m: 		number of rows
 * 		n: 		number of columns
 * 		n_max:	maximal number of nonzero entries
 */
void init_pattern(sparse *A, unsigned long m, unsigned long n, unsigned long n_max);

/*
 * Frees the members of a sparse
 *
 * Input:
 * 		A:	pointer to a sparse
 */
void free_sparse(sparse *A);


/*
 * Adds the index (i, j) to the pattern in A
 *
 * Input:
 * 		A: pointer to a sparse
 * 		i: row index
 * 		j: column index
 */
void set_pattern(sparse *A, unsigned long i, unsigned long j);

/*
 * Sets the value of A(i, j) to z. If (i, j) is not in the pattern, it is added first.
 *
 * Input:
 * 		A: pointer to a sparse
 * 		i: row index
 * 		j: column index
 * 		z: value to set
 */
void set_sparse(sparse *A, unsigned long i, unsigned long j, double z);

/*
 * Adds z to the value of A(i, j). If (i, j) is not in the pattern, it is added first.
 *
 * Input:
 * 		A: pointer to a sparse
 * 		i: row index
 * 		j: column index
 * 		z: value to add
 */
void add_sparse(sparse *A, unsigned long i, unsigned long j, double z);

/* 
 * Returns the value of a sparse at position (i, j).
 */
double get_sparse(sparse *A, unsigned long i, unsigned long j);

/*
 * Returns the value of nonzero elements in a sparse
 */
unsigned long non_zero(sparse *A);

/*
 * Reduces the memory used by A by reducing the size of A->value and A->index
 */
void garbage_collect(sparse *A);

/* 
 * Clears the values of A and reduces the size of A->index
 */
void finish_pattern(sparse *A);

/*
 * Converts the sparse into vectors i, j, a which can be used in matlab
 *
 * Input:
 * 		ii: double pointer of length non_zero(A)
 * 		jj: double pointer of length non_zero(A)
 * 		aa: double pointer of length non_zero(A)
 * 		A:	pointer to a sparse
 */
void matlab_sparse(double *ii, double *jj, double *aa, sparse *A);

#ifdef __cplusplus
}
#endif

#endif /* sparse.h */

