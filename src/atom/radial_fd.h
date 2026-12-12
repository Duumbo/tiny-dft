/* radial_fd.h -- the radial equation as a matrix eigenproblem (finite differences + LAPACK).
 *
 * The same equation as radial_solver.h, solved the other way round: discretise
 * the second derivative with the 3-point formula and diagonalise the resulting
 * matrix ([S35] Appendix A, eqs. (A.1)-(A.5)). It exists to show that both
 * methods give the same eigenvalues, and to compare their cost and accuracy
 * (apps/radial_methods.c). The SCF code uses radial_solve() (Numerov).
 */
#ifndef TINYDFT_RADIAL_FD_H
#define TINYDFT_RADIAL_FD_H

#include <stddef.h>

#include "atom/radial_grid.h"

typedef enum {
    RADIAL_FD_DENSE,   /* full N x N matrix, LAPACK dsyev: all eigenpairs        */
    RADIAL_FD_TRIDIAG  /* tridiagonal storage, LAPACK dstevr: only the nstates lowest */
} radial_fd_method;

/* The nstates lowest eigenpairs of -1/2 u'' + [v + l(l+1)/(2r^2)] u = eps u for
 * angular momentum l, on grid g.
 * eps: output, nstates eigenvalues, ascending.
 * u:   output, g->n x nstates, column-major (column k = state k, layout.h),
 *      each normalised (int u^2 dr = 1) and positive near r = 0; may be NULL
 *      to compute eigenvalues only. State k has k nodes (checked). */
void radial_fd_solve(const radial_grid *g, const double *v, int l, size_t nstates,
                     radial_fd_method method, double *eps, double *u);

#endif /* TINYDFT_RADIAL_FD_H */
