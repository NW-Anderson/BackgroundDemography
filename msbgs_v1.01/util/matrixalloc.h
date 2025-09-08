/* 
 * File:   matrixalloc.h
 * Author: Kai
 *
 * Created on 28 February 2013, 17:11
 */

#ifndef MATRIXALLOC_H
#define	MATRIXALLOC_H

#include <stdbool.h>
#include <stddef.h>

/**
 * Use to construct arrays of given length.
 * @param n The number of elements
 * @param styp The size of each element
 */
void * matrixalloc_1d(const int n, const size_t styp);
/**
 * Use to construct arrays of given length with all elements initialised to zero.
 * @param n
 * @param styp
 */
void * matrixalloc_1d_init(const int n, const size_t styp);
/**
 * Make a clone of the src array
 * @param src The source array, which was created by matrixalloc_1d or matrixalloc_1d_init.
 * @param n The number of elements
 * @param styp The size of each element
 */
void * matrixalloc_1d_clone(const void *src, const int n, const size_t styp);
/**
 * @param a Pointer to an array built by matrixalloc_1d, matrixalloc_1d_init, or matrixalloc_1d_clone.
 * @param n New size of the array
 * @param styp
 */
void * matrixalloc_1d_realloc(void *a, int n, size_t styp);
/**
 * Copy the contents of src to des. 
 * @param des The target array, which was created by matrixalloc_1d or matrixalloc_1d_init.
 * @param src The source array, which was created by matrixalloc_1d or matrixalloc_1d_init.
 * @param n The number of elements
 * @param styp The size of each element
 */
void   matrixalloc_1d_cpy1(void *des, const void *src, const int n, const size_t styp);
void   matrixalloc_1d_cpy2(void *des, const void *src, const size_t total_size);
void   matrixalloc_1d_free(void *);


/**
 * Use malloc to construct a 2D matrix for double-precision numbers.
 * @param nrow number of rows
 * @param ncol number of columns
 */
double ** matrixalloc_2d_d(const int nrow, const int ncol);
double ** matrixalloc_2d_d_init(const int nrow, const int ncol);
double ** matrixalloc_2d_d_clone(double **src, const int nrow, const int ncol);
void      matrixalloc_2d_d_cpy(double **des, double **src, const int nrow, const int ncol);
void      matrixalloc_2d_d_free(double **);

long double ** matrixalloc_2d_ld(const int nrow, const int ncol);
long double ** matrixalloc_2d_ld_init(const int nrow, const int ncol);
long double ** matrixalloc_2d_ld_clone(long double **src, const int nrow, const int ncol);
void     matrixalloc_2d_ld_cpy(long double **des, long double **src, const int nrow, const int ncol);
void     matrixalloc_2d_ld_free(long double **);

int ** matrixalloc_2d_i(const int nrow, const int ncol);
int ** matrixalloc_2d_i_init(const int nrow, const int ncol);
int ** matrixalloc_2d_i_clone(int **src, const int nrow, const int ncol);
void   matrixalloc_2d_i_cpy(int **des, int **src, const int nrow, const int ncol);
void   matrixalloc_2d_i_free(int **);

bool ** matrixalloc_2d_b(const int nrow, const int ncol);
bool ** matrixalloc_2d_b_init(const int nrow, const int ncol);
bool ** matrixalloc_2d_b_clone(bool **src, const int nrow, const int ncol);
void    matrixalloc_2d_b_cpy(bool **des, bool **src, const int nrow, const int ncol);
void    matrixalloc_2d_b_free(bool **);

#endif	/* MATRIXALLOC_H */

