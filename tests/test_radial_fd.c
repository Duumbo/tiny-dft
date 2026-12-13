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
#include "test_util.h"

enum { NS = 3 };
static int verbose = 0;

static radial_grid *make_grid(double h)
{
    double r_min = exp(-8.0), r_max = 100.0;
    size_t n = (size_t)(log(r_max / r_min) / h) + 1;
    return radial_grid_alloc_log(n, r_min, r_max);
}

static double minus_one_over_r(double r, const void *ctx)
{
    (void)ctx;
    return -1.0 / r;
}

static radial_function coulomb(const radial_grid *g)
{
    radial_function v = radial_function_alloc(g);
    radial_function_fill(&v, minus_one_over_r, NULL);
    return v;
}

/* nstates orbitals; with_u: allocate the u's on g, else eigenvalues only. */
static void alloc_orbitals(radial_orbital *orb, size_t nstates, const radial_grid *g, int with_u)
{
    for (size_t k = 0; k < nstates; k++)
        orb[k] = (radial_orbital){.s = {1.0, 0, 0}};
    if (with_u)
        for (size_t k = 0; k < nstates; k++)
            orb[k].u = radial_function_alloc(g);
}

static void free_orbitals(radial_orbital *orb, size_t nstates)
{
    for (size_t k = 0; k < nstates; k++)
        if (orb[k].u.f != NULL)
            radial_function_free(&orb[k].u);
}

/* Max relative error of the 3 lowest s states (n = 1, 2, 3) for one method. */
static double fd_error(double h, radial_fd_method m)
{
    radial_grid *g = make_grid(h);
    radial_function v = coulomb(g);
    radial_orbital orb[NS];
    alloc_orbitals(orb, NS, g, 0);
    radial_fd_solve(&v, 0, NS, m, orb);
    double worst = 0.0;
    for (int k = 0; k < NS; k++) {
        double exact = -1.0 / (2.0 * (k + 1) * (k + 1));
        worst = fmax(worst, fabs(orb[k].eps - exact) / fabs(exact));
        CHECK(orb[k].s.n == k + 1 && orb[k].s.l == 0); /* quantum numbers filled in */
    }
    if (verbose)
        printf("  FD %s h=%.4f N=%zu: eps = %.9f %.9f %.9f, max rel.err %.2e\n",
               m == RADIAL_FD_DENSE ? "dense  " : "tridiag", h, g->n, orb[0].eps, orb[1].eps,
               orb[2].eps, worst);
    radial_function_free(&v);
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
        radial_function v = coulomb(g);
        radial_orbital od[NS], ot[NS];
        alloc_orbitals(od, NS, g, 1);
        alloc_orbitals(ot, NS, g, 1);
        radial_fd_solve(&v, 0, NS, RADIAL_FD_DENSE, od);
        radial_fd_solve(&v, 0, NS, RADIAL_FD_TRIDIAG, ot);
        double de = 0.0, du = 0.0;
        for (size_t k = 0; k < NS; k++) {
            de = fmax(de, fabs(od[k].eps - ot[k].eps) / fabs(od[k].eps));
            for (size_t i = 0; i < g->n; i++)
                du = fmax(du, fabs(od[k].u.f[i] - ot[k].u.f[i]));
        }
        if (verbose)
            printf("  dense vs tridiag: max rel. eigenvalue diff %.2e, max orbital diff %.2e\n", de, du);
        CHECK(de < 1e-10);
        CHECK(du < 1e-10);
        free_orbitals(od, NS);
        free_orbitals(ot, NS);
        radial_function_free(&v);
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
            radial_function v = coulomb(g);
            radial_orbital ofd[NS], onum = {.u = radial_function_alloc(g)};
            alloc_orbitals(ofd, NS, g, 0);
            radial_fd_solve(&v, 0, NS, RADIAL_FD_TRIDIAG, ofd);
            diff[j] = 0.0;
            for (int k = 0; k < NS; k++) {
                onum.s = ofd[k].s;     /* same (n, l) */
                onum.eps = ofd[k].eps; /* FD eigenvalue as the starting guess */
                radial_solve(&v, 1.0, &onum, 1e-10);
                diff[j] = fmax(diff[j], fabs(ofd[k].eps - onum.eps) / fabs(onum.eps));
            }
            if (verbose)
                printf("  h=%.4f: max rel. |eps_FD - eps_Numerov| = %.2e\n", hs[j], diff[j]);
            radial_function_free(&onum.u);
            radial_function_free(&v);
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
        radial_function v = coulomb(g);
        radial_orbital orb[2];
        alloc_orbitals(orb, 2, g, 0);
        radial_fd_solve(&v, 1, 2, RADIAL_FD_TRIDIAG, orb);
        if (verbose)
            printf("  l=1, h=0.005: eps = %.9f %.9f (exact -0.125, -0.055556)\n", orb[0].eps, orb[1].eps);
        CHECK(orb[0].s.n == 2 && orb[1].s.n == 3 && orb[0].s.l == 1);
        CHECK_CLOSE(orb[0].eps, -0.125, 2e-5 * 0.125);
        CHECK_CLOSE(orb[1].eps, -1.0 / 18.0, 2e-5 / 18.0);
        radial_function_free(&v);
        radial_grid_free(g);
    }

    return TEST_REPORT("test_radial_fd");
}
