/* test_radial_solver.c -- hydrogen-like ions, where everything is known exactly.
 *
 * Reference values (Hartree units):
 *   eigenvalues  eps_n = -Z^2/(2 n^2)        [S36] eq. 18.39.35; [S35] eq. (2.24) (in Ry)
 *   1s orbital   u = 2 Z^{3/2} r e^{-Z r}    [S36] eq. 18.39.34 with n=1, l=0;  (u_1s below)
 *                                            [S35] eq. (2.29) gives the same (u = r R, R = sqrt(4 pi) psi)
 *   2p orbital   u = (1/2) sqrt(Z/6) Z^2 r^2 e^{-Z r/2}   [S36] eq. 18.39.34 with n=2, l=1
 *
 * Grid as in the [S35] code: x_min = -8 (r_min = e^{-8}/Z), r_max = 100 bohr,
 * step h ~ 0.01 in ln r. Tolerances: see the comments at each check; they are
 * set from the measured errors (run with -v to print them).
 * Measured at h = 0.01 (2026-12-12): eigenvalue relative errors 1.6e-10 to
 * 4.9e-9 (worst: 4s), the same for Z = 1, 3, 10.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "atom/radial_grid.h"
#include "atom/radial_solver.h"
#include "test_util.h"

static int verbose = 0;

/* Grid with step close to h, from e^{-8}/Z to r_max. */
static radial_grid *make_grid(double Z, double r_max, double h)
{
    double r_min = exp(-8.0) / Z;
    size_t n = (size_t)(log(r_max / r_min) / h) + 1;
    return radial_grid_alloc_log(n, r_min, r_max);
}

/* Analytic functions for radial_function_fill(); ctx points to Z. */
static double coulomb(double r, const void *ctx)
{
    return -*(const double *)ctx / r;
}

/* Exact hydrogen-like orbitals u = r R ([S36] eq. 18.39.34). */
static double u_1s(double r, const void *ctx)
{
    const double Z = *(const double *)ctx;
    return 2.0 * pow(Z, 1.5) * r * exp(-Z * r);
}

static double u_2p(double r, const void *ctx)
{
    const double Z = *(const double *)ctx;
    return 0.5 * sqrt(Z / 6.0) * Z * Z * r * r * exp(-Z * r / 2.0);
}

/* Solve the state (n, l) in -Z/r; orb->u must be allocated on g. */
static double solve_coulomb(const radial_grid *g, double Z, int n, int l, radial_orbital *orb)
{
    radial_function v = radial_function_alloc(g);
    radial_function_fill(&v, coulomb, &Z);
    orb->s = (shell){1.0, n, l};
    orb->eps = 0.0;
    radial_solve(&v, Z, orb, 1e-10); /* see radial_solver.h on tol */
    radial_function_free(&v);
    return orb->eps;
}

/* Max relative error |eps - exact|/|exact| over all (n, l) with n <= nmax. */
static double max_eigen_error(double Z, double h, int nmax)
{
    radial_grid *g = make_grid(Z, 100.0, h);
    radial_orbital orb = {.u = radial_function_alloc(g)};
    double worst = 0.0;
    for (int n = 1; n <= nmax; n++)
        for (int l = 0; l < n; l++) {
            double e = solve_coulomb(g, Z, n, l, &orb);
            double exact = -Z * Z / (2.0 * n * n);
            double err = fabs(e - exact) / fabs(exact);
            if (verbose)
                printf("  Z=%g h=%.4f n=%d l=%d eps=%.12f rel.err=%.2e\n", Z, h, n, l, e, err);
            if (err > worst)
                worst = err;
        }
    radial_function_free(&orb.u);
    radial_grid_free(g);
    return worst;
}

static double max_orbital_error(double Z, int n, int l)
{
    radial_grid *g = make_grid(Z, 100.0, 0.01);
    radial_orbital orb = {.u = radial_function_alloc(g)};
    solve_coulomb(g, Z, n, l, &orb);
    radial_function exact = radial_function_alloc(g);
    radial_function_fill(&exact, (n == 1 && l == 0) ? u_1s : u_2p, &Z); /* only 1s, 2p used */
    double worst = 0.0;
    for (size_t i = 0; i < g->n; i++)
        worst = fmax(worst, fabs(orb.u.f[i] - exact.f[i]));
    radial_function_free(&exact);
    if (verbose)
        printf("  orbital Z=%g n=%d l=%d max|u - exact| = %.2e\n", Z, n, l, worst);
    radial_function_free(&orb.u);
    radial_grid_free(g);
    return worst;
}

/* radial_count_nodes on hand-made functions (review of PR #3). */
static void test_count_nodes(void)
{
    radial_grid *g = radial_grid_alloc_log(1001, 1e-3, 10.0);
    radial_function u = radial_function_alloc(g);
    const double *r = g->r;

    /* (a) Zeros between samples: u = r (r - 1)(r - 2) e^{-r} has nodes at
     * r = 1 and r = 2; check that neither is a grid point, so the count
     * really comes from sign changes between samples. */
    int on_grid = 0;
    for (size_t i = 0; i < g->n; i++) {
        u.f[i] = r[i] * (r[i] - 1.0) * (r[i] - 2.0) * exp(-r[i]);
        on_grid |= (u.f[i] == 0.0);
    }
    CHECK(!on_grid);
    CHECK(radial_count_nodes(&u) == 2);

    /* (b) A zero exactly at a sample counts once, not zero or two times. */
    const size_t k = 500;
    for (size_t i = 0; i < g->n; i++)
        u.f[i] = (r[i] - r[k]) * exp(-r[i]);
    CHECK(u.f[k] == 0.0);
    CHECK(radial_count_nodes(&u) == 1);

    /* (c) Rounding noise around a true node counts once: alternate signs of
     * size 1e-16 (below the 1e-12 relative threshold) on the 3 samples
     * nearest to the zero. */
    for (size_t i = 0; i < g->n; i++)
        u.f[i] = (r[i] - r[k]) * exp(-r[i]);
    u.f[k - 1] = 1e-16;
    u.f[k] = -1e-16;
    u.f[k + 1] = 1e-16;
    CHECK(radial_count_nodes(&u) == 1);

    /* (d) A nodeless function with a noisy tail (|u| ~ 1e-17 max|u|, random
     * signs, as LAPACK eigenvectors have) has 0 nodes. */
    for (size_t i = 0; i < g->n; i++)
        u.f[i] = r[i] * exp(-r[i]);
    for (size_t i = 900; i < g->n; i++)
        u.f[i] = (i % 3 ? 1.0 : -1.0) * 1e-17;
    CHECK(radial_count_nodes(&u) == 0);

    radial_function_free(&u);
    radial_grid_free(g);
}

int main(int argc, char **argv)
{
    verbose = (argc > 1 && strcmp(argv[1], "-v") == 0);

    test_count_nodes();

    /* Eigenvalues, h = 0.01, relative error. The grid scales with 1/Z, so
     * the error scales with |eps| ~ Z^2: a relative bound is the fair test.
     * Measured worst errors are printed with -v. 1e-8 relative: the NIST
     * micro-Hartree data for the largest M2 atom (Ne, E_tot ~ -128 Ha) mean
     * a relative precision of ~1e-8. */
    CHECK(max_eigen_error(1.0, 0.01, 4) < 1e-8);
    CHECK(max_eigen_error(3.0, 0.01, 3) < 1e-8);
    CHECK(max_eigen_error(10.0, 0.01, 2) < 1e-8); /* deep states: tail safeguard */

    /* Order of convergence. Numerov's local error is O(h^6) per step
     * ([S35] eq. (1.30)); over ~1/h steps the global error should be O(h^4),
     * so halving h divides the error by ~2^4 = 16 (measured: 16.0). The band
     * [12, 20] fails if the order drops to 3 (ratio 8) or the result is a
     * coincidence of one grid. */
    double e1 = max_eigen_error(1.0, 0.04, 3), e2 = max_eigen_error(1.0, 0.02, 3);
    if (verbose)
        printf("  error ratio h=0.04 / h=0.02: %.1f\n", e1 / e2);
    CHECK(e1 / e2 > 12.0 && e1 / e2 < 20.0);

    /* Orbitals against the exact functions, pointwise. Measured max errors
     * 2.4e-10 to 4.2e-10 (printed with -v), for orbital maxima of order 1;
     * 1e-8 leaves a factor ~20. */
    CHECK(max_orbital_error(1.0, 1, 0) < 1e-8);
    CHECK(max_orbital_error(1.0, 2, 1) < 1e-8);
    CHECK(max_orbital_error(3.0, 1, 0) < 1e-8);

    return TEST_REPORT("test_radial_solver");
}
