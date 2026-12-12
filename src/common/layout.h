/* layout.h -- memory layout of matrices.
 *
 * Convention: every matrix is stored COLUMN-MAJOR in a flat array, the layout
 * the underlying LAPACK routines work in. LAPACKE accepts row-major input too,
 * but "using row-major ordering may require more memory and time than
 * column-major ordering" [S27, LAPACKE page], so we never use it.
 *
 * Element (i, j) of a matrix with nrow rows (leading dimension nrow) is at
 * a[idx_cm(i, j, nrow)]. Each column is contiguous: for eigenvector matrices,
 * column j is the j-th eigenvector.
 *
 * Hermitian and real-symmetric matrices: only ONE triangle is filled. LAPACK
 * routines for these matrices take UPLO and only read that triangle; "the
 * remaining elements of the array need not be set" [S27, Users' Guide,
 * "Conventional Storage", lug/node122.html]. tiny-dft fills the UPPER triangle
 * (i <= j) and calls LAPACK with UPLO = 'U'.
 *
 * Small fixed-size 3x3 arrays (lattice vectors) are not LAPACK matrices and
 * use plain C indexing, a[i][k] = component k of vector i.
 */
#ifndef TINYDFT_LAYOUT_H
#define TINYDFT_LAYOUT_H

#include <stddef.h>

/* Column-major index of element (i, j); nrow = number of rows (leading dimension). */
static inline size_t idx_cm(size_t i, size_t j, size_t nrow)
{
    return i + j * nrow;
}

#endif /* TINYDFT_LAYOUT_H */
