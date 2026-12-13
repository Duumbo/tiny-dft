/* radial_fd.c -- finite-difference matrix form of the radial equation.
 *
 * Starting point: the radial equation in x = ln r for y = u/sqrt(r), [S35]
 * eq. (2.35) with hbar = m = 1, rearranged [derived]:
 *
 *     -y'' + [(l + 1/2)^2 + 2 r^2 v(r)] y = E 2 r^2 y.
 *
 * Second derivative by the 3-point formula on the uniform x grid,
 * y'' ~ (y_{i+1} - 2 y_i + y_{i-1})/h^2 with error O(h^2) ([S35] eqs. (1.27)-(1.28),
 * (A.1)). This gives a symmetric tridiagonal matrix A and the diagonal positive
 * weight B = diag(2 r_i^2):
 *
 *     A y = E B y,   A_ii = 2/h^2 + (l+1/2)^2 + 2 r_i^2 v_i,   A_{i,i+1} = -1/h^2.
 *
 * Boundaries [derived]:
 *   right: y = 0 beyond r_max (the bound state has decayed there);
 *   left:  NOT y = 0. Near the origin u ~ r^{l+1} ([S35] eq. (2.21)), so
 *          y = u/sqrt(r) ~ e^{(l+1/2) x}, and the missing point is
 *          y_{-1} = e^{-(l+1/2) h} y_0. Then A_00 = (2 - e^{-(l+1/2)h})/h^2 + ...
 *          With y_{-1} = 0 instead, the eigenvalues stop converging at a
 *          relative error ~1e-3 for l = 0 (measured 2026-12-12, x_min = -8):
 *          e^{x/2} is still ~0.02 at x = -8.
 *
 * [derived] With z = B^{1/2} y this becomes the standard symmetric problem
 * C z = E z, C = B^{-1/2} A B^{-1/2}, still tridiagonal:
 *
 *     C_ii = A_ii / (2 r_i^2),   C_{i,i+1} = -1 / (h^2 * 2 r_i r_{i+1}).
 *
 * Back-transformation: u = sqrt(r) y = z / sqrt(2 r).
 *
 * LAPACK [S27]:
 *   dsyev  "computes all eigenvalues and, optionally, eigenvectors of a real
 *          symmetric matrix"; only the UPLO = 'U' triangle is set (layout.h);
 *          "the eigenvalues in ascending order".
 *   dstevr "computes selected eigenvalues and, optionally, eigenvectors of a
 *          real symmetric tridiagonal matrix"; RANGE = 'I': "the IL-th through
 *          IU-th eigenvalues will be found".
 *
 * Accuracy: C has entries up to ~1/(h^2 r_min^2) (1e7 to 1e11 on the grids used),
 * while the eigenvalues wanted are of order 1. With ABSTOL <= 0, dstevr uses
 * "EPS*|T|" as tolerance, an ABSOLUTE accuracy, and the low eigenvalues drown
 * in rounding (measured 2026-12-12: errors growing as h shrinks, and > 100%
 * at x_min = -16). The dstevr documentation: "If high relative accuracy is
 * important, set ABSTOL to DLAMCH( 'Safe minimum' )" (with the caveat "The
 * current code does not make any guarantees about high relative accuracy");
 * this is used here, and tests/test_radial_fd.c measures the result (clean
 * O(h^2)). dsyev has no tolerance argument; measured: it agrees with the
 * dstevr result to 1e-14 .. 1e-12 relative for h = 0.04 .. 0.005.
 */
#include "atom/radial_fd.h"

#include <lapacke.h>
#include <math.h>
#include <stdlib.h>

#include "atom/radial_solver.h" /* radial_count_nodes */
#include "common/check.h"
#include "common/layout.h"

/* Fill the diagonal d[N] and off-diagonal e[N-1] of C. */
static void build_tridiagonal(const radial_grid *g, const double *v, int l,
                              double *d, double *e)
{
    const size_t N = g->n;
    const double h = radial_grid_step(g);
    const double lh2 = (l + 0.5) * (l + 0.5);
    for (size_t i = 0; i < N; i++) {
        const double r = g->r[i];
        TD_ASSERT(isfinite(v[i]), "potential must be finite on the grid");
        const double kin = (i == 0) ? (2.0 - exp(-(l + 0.5) * h)) / (h * h) : 2.0 / (h * h);
        d[i] = (kin + lh2 + 2.0 * r * r * v[i]) / (2.0 * r * r);
        if (i + 1 < N)
            e[i] = -1.0 / (h * h * 2.0 * r * g->r[i + 1]);
    }
}

/* z (one column of the eigenvector matrix) -> normalised u. */
static void back_transform(const double *z, radial_function *uf)
{
    const radial_grid *g = uf->grid;
    const size_t N = g->n;
    double *u = uf->f;
    radial_function u2 = radial_function_alloc(g);
    for (size_t i = 0; i < N; i++) {
        u[i] = z[i] / sqrt(2.0 * g->r[i]);
        u2.f[i] = u[i] * u[i];
    }
    const double norm = radial_integrate(&u2);
    TD_ASSERT(norm > 0.0, "zero eigenvector");
    /* Sign: positive near the origin, as radial_solve(). The first point where
     * |u| exceeds 1e-12 of the maximum decides (u -> 0 at r_min). */
    double umax = 0.0;
    for (size_t i = 0; i < N; i++)
        umax = fmax(umax, fabs(u[i]));
    size_t i0 = 0;
    while (i0 < N && fabs(u[i0]) < 1e-12 * umax)
        i0++;
    const double s = (u[i0] < 0.0 ? -1.0 : 1.0) / sqrt(norm);
    for (size_t i = 0; i < N; i++)
        u[i] *= s;
    radial_function_free(&u2);
}

/* Preconditions of radial_fd_solve(); returns 1 if the orbitals are wanted
 * (every orb[k].u allocated on v's grid), 0 if only the eigenvalues are. */
static int check_arguments(const radial_function *vf, int l, size_t nstates,
                           const radial_orbital *orb)
{
    radial_function_check(vf);
    TD_ASSERT(orb != NULL, "NULL orbitals");
    TD_ASSERT(l >= 0, "l must be >= 0");
    TD_ASSERT(nstates >= 1 && nstates <= vf->grid->n, "need 1 <= nstates <= grid size");
    const int want_u = (orb[0].u.f != NULL);
    for (size_t k = 0; k < nstates; k++) {
        TD_ASSERT((orb[k].u.f != NULL) == want_u, "allocate all orbitals or none");
        if (want_u)
            radial_function_check_same_grid(vf, &orb[k].u);
    }
    return want_u;
}

/* Dense path: copy C (d, e) into the upper triangle of a full N x N matrix and
 * call dsyev [S27]. Writes the nstates lowest eigenvalues to eps. Returns the
 * N x N array (column-major): with jobz = 'V' its first nstates columns are the
 * eigenvectors; the caller frees it in both cases. */
static double *solve_dense(const double *d, const double *e, size_t N, size_t nstates,
                           char jobz, double *eps)
{
    double *a = calloc(N * N, sizeof *a);
    double *w = malloc(N * sizeof *w);
    TD_ASSERT(a != NULL && w != NULL, "out of memory (dense N x N matrix)");
    for (size_t i = 0; i < N; i++) {
        a[idx_cm(i, i, N)] = d[i];
        if (i + 1 < N)
            a[idx_cm(i, i + 1, N)] = e[i]; /* upper triangle only, UPLO = 'U' */
    }
    lapack_int info = LAPACKE_dsyev(LAPACK_COL_MAJOR, jobz, 'U', (lapack_int)N, a,
                                    (lapack_int)N, w);
    TD_ASSERT(info == 0, "dsyev failed");
    for (size_t k = 0; k < nstates; k++)
        eps[k] = w[k];
    free(w);
    return a;
}

/* Tridiagonal path: dstevr [S27] with RANGE = 'I' for eigenpairs 1..nstates and
 * ABSTOL = dlamch('S') (relative accuracy, see the header comment). d and e are
 * overwritten. Writes the eigenvalues to eps. Returns the N x nstates
 * eigenvectors (column-major) if jobz = 'V', NULL otherwise. */
static double *solve_tridiag(double *d, double *e, size_t N, size_t nstates,
                             char jobz, double *eps)
{
    double *w = malloc(N * sizeof *w);
    lapack_int *isuppz = malloc(2 * nstates * sizeof *isuppz);
    TD_ASSERT(w != NULL && isuppz != NULL, "out of memory");
    double *z = NULL;
    if (jobz == 'V') {
        z = malloc(N * nstates * sizeof *z);
        TD_ASSERT(z != NULL, "out of memory");
    }
    lapack_int m = 0;
    double zdummy = 0.0;
    lapack_int info = LAPACKE_dstevr(LAPACK_COL_MAJOR, jobz, 'I', (lapack_int)N, d, e,
                                     0.0, 0.0, 1, (lapack_int)nstates,
                                     LAPACKE_dlamch('S'), &m, w,
                                     z ? z : &zdummy, (lapack_int)N, isuppz);
    TD_ASSERT(info == 0, "dstevr failed");
    TD_ASSERT((size_t)m == nstates, "dstevr returned the wrong number of eigenvalues");
    for (size_t k = 0; k < nstates; k++)
        eps[k] = w[k];
    free(w);
    free(isuppz);
    return z;
}

/* Fill orb[0..nstates-1] from the eigenvalues eps and, if z != NULL, the
 * eigenvectors of C (column k of the column-major N x ... array z). */
static void store_orbitals(const double *eps, const double *z, size_t N, int l,
                           size_t nstates, radial_orbital *orb)
{
    for (size_t k = 0; k + 1 < nstates; k++)
        TD_ASSERT(eps[k] < eps[k + 1], "eigenvalues must be ascending and non-degenerate");
    for (size_t k = 0; k < nstates; k++) {
        orb[k].s.n = l + 1 + (int)k;
        orb[k].s.l = l;
        orb[k].eps = eps[k];
        if (z != NULL) {
            back_transform(z + idx_cm(0, k, N), &orb[k].u);
            /* The k-th state of a given l has k nodes ([S35] sec. 2.2.2: n - l - 1). */
            TD_ASSERT(radial_count_nodes(&orb[k].u) == (int)k, "eigenvector has the wrong node count");
        }
    }
}

void radial_fd_solve(const radial_function *vf, int l, size_t nstates,
                     radial_fd_method method, radial_orbital *orb)
{
    const int want_u = check_arguments(vf, l, nstates, orb);
    const char jobz = want_u ? 'V' : 'N';
    const size_t N = vf->grid->n;

    double *eps = malloc(nstates * sizeof *eps);
    double *d = malloc(N * sizeof *d);
    double *e = malloc(N * sizeof *e);
    TD_ASSERT(eps != NULL && d != NULL && e != NULL, "out of memory");
    build_tridiagonal(vf->grid, vf->f, l, d, e);

    double *z; /* eigenvectors of C, column-major (dense: also when jobz = 'N') */
    if (method == RADIAL_FD_DENSE) {
        z = solve_dense(d, e, N, nstates, jobz, eps);
    } else {
        TD_ASSERT(method == RADIAL_FD_TRIDIAG, "unknown method");
        z = solve_tridiag(d, e, N, nstates, jobz, eps);
    }
    store_orbitals(eps, want_u ? z : NULL, N, l, nstates, orb);

    free(eps);
    free(z);
    free(d);
    free(e);
}
