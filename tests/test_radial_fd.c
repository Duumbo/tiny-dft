/* test_radial_fd.c -- the matrix (finite-difference + LAPACK) radial solver,
 * and its equivalence with the Numerov shooting solver.
 *
 * Reference: hydrogen eps_n = -1/(2 n^2) [S36] eq. 18.39.35.
 * Grid as in test_radial_solver.c: x_min = -8, r_max = 100.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "atom/radial_fd.h"
#include "atom/radial_grid.h"
#include "atom/radial_solver.h"
#include "common/layout.h"
#include "test_util.h"

static int verbose = 0;

static radial_grid *make_grid(double h)
{
    double r_min = exp(-8.0), r_max = 100.0;
    size_t n = (size_t)(log(r_max / r_min) / h) + 1;
    return radial_grid_alloc_log(n, r_min, r_max);
}

static double *coulomb(const radial_grid *g)
{
    double *v = malloc(g->n * sizeof *v);
    for (size_t i = 0; i < g->n; i++)
        v[i] = -1.0 / g->r[i];
    return v;
}

/* Max relative error of the 3 lowest s states (n = 1, 2, 3) for one method. */
static double fd_error(double h, radial_fd_method m)
{
    radial_grid *g = make_grid(h);
    double *v = coulomb(g), eps[3];
    radial_fd_solve(g, v, 0, 3, m, eps, NULL);
    double worst = 0.0;
    for (int k = 0; k < 3; k++) {
        double exact = -1.0 / (2.0 * (k + 1) * (k + 1));
        worst = fmax(worst, fabs(eps[k] - exact) / fabs(exact));
    }
    if (verbose)
        printf("  FD %s h=%.4f N=%zu: eps = %.9f %.9f %.9f, max rel.err %.2e\n",
               m == RADIAL_FD_DENSE ? "dense  " : "tridiag", h, g->n, eps[0], eps[1], eps[2], worst);
    free(v);
    radial_grid_free(g);
    return worst;
}

int main(int argc, char **argv)
{
    verbose = (argc > 1 && strcmp(argv[1], "-v") == 0);

    /* 1. Dense (dsyev) and tridiagonal (dstevr) diagonalise the same matrix:
     * eigenvalues and eigenvectors must agree to rounding. Measured at
     * h = 0.02: 3.2e-13 (eigenvalues, relative), 4.2e-13 (orbitals). 1e-10
     * leaves a factor > 200 for other platforms' BLAS. */
    {
        radial_grid *g = make_grid(0.02);
        double *v = coulomb(g);
        double ed[3], et[3];
        double *ud = malloc(3 * g->n * sizeof *ud), *ut = malloc(3 * g->n * sizeof *ut);
        radial_fd_solve(g, v, 0, 3, RADIAL_FD_DENSE, ed, ud);
        radial_fd_solve(g, v, 0, 3, RADIAL_FD_TRIDIAG, et, ut);
        double de = 0.0, du = 0.0;
        for (size_t k = 0; k < 3; k++) {
            de = fmax(de, fabs(ed[k] - et[k]) / fabs(ed[k]));
            for (size_t i = 0; i < g->n; i++)
                du = fmax(du, fabs(ud[idx_cm(i, k, g->n)] - ut[idx_cm(i, k, g->n)]));
        }
        if (verbose)
            printf("  dense vs tridiag: max rel. eigenvalue diff %.2e, max orbital diff %.2e\n", de, du);
        CHECK(de < 1e-10);
        CHECK(du < 1e-10);
        free(ud);
        free(ut);
        free(v);
        radial_grid_free(g);
    }

    /* 2. Order of convergence of the 3-point formula: error O(h^2)
     * ([S35] eq. (1.28)), so halving h divides the error by ~4 (measured 4.01).
     * Band [3, 5]: fails if the boundary or rounding errors dominate again. */
    {
        double e1 = fd_error(0.04, RADIAL_FD_TRIDIAG), e2 = fd_error(0.02, RADIAL_FD_TRIDIAG);
        if (verbose)
            printf("  FD error ratio h=0.04 / h=0.02: %.2f\n", e1 / e2);
        CHECK(e1 / e2 > 3.0 && e1 / e2 < 5.0);
    }

    /* 3. Equivalence with Numerov: on the same grid both approximate the same
     * eigenvalues; the difference is the FD discretisation error, which must
     * shrink as h^2 while Numerov's (h^4) is negligible beside it. Measured
     * max relative |eps_FD - eps_Numerov|: 3.77e-5 (h = 0.01), 9.31e-6
     * (h = 0.005), ratio 4.05. Bound 2e-5 at h = 0.005 (factor 2), ratio in [3, 5]. */
    {
        double diff[2];
        const double hs[2] = {0.01, 0.005};
        for (int j = 0; j < 2; j++) {
            radial_grid *g = make_grid(hs[j]);
            double *v = coulomb(g), eps[3];
            double *u = malloc(g->n * sizeof *u);
            radial_fd_solve(g, v, 0, 3, RADIAL_FD_TRIDIAG, eps, NULL);
            diff[j] = 0.0;
            for (int k = 0; k < 3; k++) {
                double en = radial_solve(g, v, 1.0, k + 1, 0, eps[k], 1e-10, u);
                diff[j] = fmax(diff[j], fabs(eps[k] - en) / fabs(en));
            }
            if (verbose)
                printf("  h=%.4f: max rel. |eps_FD - eps_Numerov| = %.2e\n", hs[j], diff[j]);
            free(u);
            free(v);
            radial_grid_free(g);
        }
        CHECK(diff[1] < 2e-5);
        CHECK(diff[0] / diff[1] > 3.0 && diff[0] / diff[1] < 5.0);
    }

    /* 4. p states (l = 1) through the same matrix: n = 2, 3. Measured relative
     * errors at h = 0.005: 1.4e-6 and 5.5e-6; bound 2e-5 (the same FD
     * accuracy as for s states, test 3). */
    {
        radial_grid *g = make_grid(0.005);
        double *v = coulomb(g), eps[2];
        radial_fd_solve(g, v, 1, 2, RADIAL_FD_TRIDIAG, eps, NULL);
        if (verbose)
            printf("  l=1, h=0.005: eps = %.9f %.9f (exact -0.125, -0.055556)\n", eps[0], eps[1]);
        CHECK_CLOSE(eps[0], -0.125, 2e-5 * 0.125);
        CHECK_CLOSE(eps[1], -1.0 / 18.0, 2e-5 / 18.0);
        free(v);
        radial_grid_free(g);
    }

    return TEST_REPORT("test_radial_fd");
}
