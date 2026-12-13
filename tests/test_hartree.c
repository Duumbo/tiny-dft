/* test_hartree.c -- Hartree potential of a spherical density (M2.2).
 *
 * Reference: the 1s hydrogen-like density n(r) = (Z^3/pi) e^{-2Zr} (one electron),
 * from the orbital [S35] eq. (D.4) / eq. (2.29). Its potential, from [S35] eq. (6.32)
 * in the two-integral form of hartree.h, integrated in closed form [derived]:
 *   Q(r) = 1 - e^{-2Zr} (1 + 2Zr + 2Z^2 r^2),
 *   int_r^inf 4 pi s n(s) ds = 4 Z^3 int_r^inf s e^{-2Zs} ds = e^{-2Zr} (Z + 2 Z^2 r),
 * so that
 *
 *     V_H(r) = Q(r)/r + e^{-2Zr} (Z + 2 Z^2 r) = 1/r - (Z + 1/r) e^{-2Zr}.
 *
 * and its Coulomb self-interaction  int n V_H d^3r = (5/8) Z Ha
 * ([S35] eqs. (D.7)-(D.9): "5/4 Z Ry", 1 Ha = 2 Ry by [S35] eq. (2.20)).
 *
 * Run with -v to print the measured errors.
 */
#define _XOPEN_SOURCE 700 /* fork, waitpid, M_PI */

#include <math.h>
#include <signal.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "atom/hartree.h"
#include "atom/radial_grid.h"
#include "test_util.h"

static int verbose = 0;

/* Grid with step close to h, from e^{-8}/Z to 50/Z (same r_min as the solver tests;
 * at Z r = 50 the density is e^{-100} of its value at the origin). */
static radial_grid *make_grid(double Z, double h)
{
    const double r_min = exp(-8.0) / Z, r_max = 50.0 / Z;
    size_t n = (size_t)(log(r_max / r_min) / h) + 1;
    return radial_grid_alloc_log(n, r_min, r_max);
}

static double density_1s(double r, const void *ctx)
{
    const double Z = *(const double *)ctx;
    return Z * Z * Z / M_PI * exp(-2.0 * Z * r);
}

/* 1/r - (Z + 1/r) e^{-2Zr}, written with expm1 to avoid the cancellation of
 * 1/r against e^{-2Zr}/r near the origin. */
static double v_h_1s(double r, const void *ctx)
{
    const double Z = *(const double *)ctx;
    return -expm1(-2.0 * Z * r) / r - Z * exp(-2.0 * Z * r);
}

static double four_pi_r2(double r, const void *ctx)
{
    (void)ctx;
    return 4.0 * M_PI * r * r;
}

/* Max relative error of V_H on the grid of step h, and the error of the Coulomb
 * integral int 4 pi r^2 n V_H dr relative to 5Z/8. */
static void errors_1s(double Z, double h, double *err_v, double *err_j)
{
    radial_grid *g = make_grid(Z, h);
    radial_function n = radial_function_alloc(g), v = radial_function_alloc(g),
                    w = radial_function_alloc(g), nv = radial_function_alloc(g);
    radial_function_fill(&n, density_1s, &Z);
    radial_function_fill(&w, four_pi_r2, NULL);
    radial_hartree(&n, &v);

    *err_v = 0.0;
    for (size_t i = 0; i < g->n; i++) {
        const double exact = v_h_1s(g->r[i], &Z);
        *err_v = fmax(*err_v, fabs(v.f[i] - exact) / exact);
        nv.f[i] = w.f[i] * n.f[i] * v.f[i];
    }
    *err_j = fabs(radial_integrate(&nv) - 0.625 * Z) / (0.625 * Z);
    if (verbose)
        printf("  Z = %g  h = %.4f  N = %5zu  max rel err V_H = %.3e  rel err J = %.3e\n",
               Z, h, g->n, *err_v, *err_j);

    radial_function_free(&n);
    radial_function_free(&v);
    radial_function_free(&w);
    radial_function_free(&nv);
    radial_grid_free(g);
}

static void test_1s(double Z)
{
    double ev1, ej1, ev2, ej2, ev3, ej3;
    errors_1s(Z, 0.04, &ev1, &ej1);
    errors_1s(Z, 0.02, &ev2, &ej2);
    errors_1s(Z, 0.01, &ev3, &ej3);
    /* Order of the method: the error ratio between h and h/2 is 2^p, ~16 for
     * O(h^4). Measured at h = 0.04 / 0.02, above the rounding floor (~2e-10)
     * that one of the methods reaches at h = 0.01. [12, 20] as for Numerov. */
    if (verbose)
        printf("  Z = %g  error ratio V_H (h = 0.04 / 0.02) = %.2f\n", Z, ev1 / ev2);
    CHECK(ev1 / ev2 > 12.0 && ev1 / ev2 < 20.0);
    /* Accuracy at h = 0.01. Tolerances: about 10 x the larger of the errors
     * measured with the two methods of M2.2 (2026-12-12, see the PR), so that the
     * test catches a lost order of accuracy but not rounding changes. Both are far
     * below the 1e-6 Ha targeted for the atoms (M2.5). */
    CHECK(ev3 < 4e-9);
    CHECK(ej3 < 2e-9);
}

/* Run f in a child process; return 1 if it was killed by SIGABRT (TD_ASSERT). */
static int aborts(void (*f)(void))
{
    fflush(NULL);
    pid_t pid = fork();
    if (pid == 0) {
        if (freopen("/dev/null", "w", stderr) == NULL)
            _exit(2);
        f();
        _exit(0);
    }
    int status = 0;
    waitpid(pid, &status, 0);
    return WIFSIGNALED(status) && WTERMSIG(status) == SIGABRT;
}

static void mixed_grids(void)
{
    radial_grid *g1 = make_grid(1.0, 0.05), *g2 = make_grid(1.0, 0.05);
    radial_function n = radial_function_alloc(g1), v = radial_function_alloc(g2);
    radial_hartree(&n, &v);
}

static void negative_density(void)
{
    const double Z = 1.0;
    radial_grid *g = make_grid(Z, 0.05);
    radial_function n = radial_function_alloc(g), v = radial_function_alloc(g);
    radial_function_fill(&n, density_1s, &Z);
    n.f[g->n / 2] = -1e-3;
    radial_hartree(&n, &v);
}

static void not_decayed(void)
{
    const double Z = 1.0;
    radial_grid *g = radial_grid_alloc_log(500, 1e-4, 5.0); /* n(5) = e^{-10}/pi */
    radial_function n = radial_function_alloc(g), v = radial_function_alloc(g);
    radial_function_fill(&n, density_1s, &Z);
    radial_hartree(&n, &v);
}

int main(int argc, char **argv)
{
    verbose = (argc > 1 && strcmp(argv[1], "-v") == 0);
    test_1s(1.0);
    test_1s(2.0);
    CHECK(aborts(mixed_grids));
    CHECK(aborts(negative_density));
    CHECK(aborts(not_decayed));
    return TEST_REPORT("test_hartree");
}
