/* hartree_methods.c -- accuracy and cost of radial_hartree() (M2.2).
 *
 * The same program is in both M2.2 pull requests (A: running integrals,
 * B: Numerov), so that their outputs can be compared line by line.
 *
 * Density: hydrogen 1s, n(r) = e^{-2r}/pi (Z = 1), on log grids from e^{-8} to 50
 * with decreasing step h. Reference values (see tests/test_hartree.c):
 *   V_H(r) = 1/r - (1 + 1/r) e^{-2r}  [derived from [S35] eq. (6.32)],
 *   J = int n V_H d^3r = 5/8 Ha       [S35] eqs. (D.7)-(D.9).
 * Output (stdout): plain-text table, one line per h:
 *   h  N  time_s  max_rel_err_V  rel_err_J
 * time_s: wall time of one radial_hartree() call, best of REPEAT runs.
 */
#define _XOPEN_SOURCE 700 /* clock_gettime, M_PI */

#include <math.h>
#include <stdio.h>
#include <time.h>

#include "atom/hartree.h"
#include "atom/radial_grid.h"

enum { REPEAT = 20 };

static double now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static double density_1s(double r, const void *ctx)
{
    (void)ctx;
    return exp(-2.0 * r) / M_PI;
}

int main(void)
{
    const double r_min = exp(-8.0), r_max = 50.0;
    printf("# radial_hartree(), hydrogen 1s density, grid e^-8 .. 50\n");
    printf("# %8s %7s %12s %14s %12s\n", "h", "N", "time_s", "max_rel_err_V", "rel_err_J");
    for (double h = 0.08; h > 0.0003; h /= 2.0) {
        radial_grid *g = radial_grid_alloc_log((size_t)(log(r_max / r_min) / h) + 1, r_min, r_max);
        radial_function n = radial_function_alloc(g), v = radial_function_alloc(g),
                        nv = radial_function_alloc(g);
        radial_function_fill(&n, density_1s, NULL);

        double best = INFINITY;
        for (int k = 0; k < REPEAT; k++) {
            const double t0 = now();
            radial_hartree(&n, &v);
            best = fmin(best, now() - t0);
        }

        double err_v = 0.0;
        for (size_t i = 0; i < g->n; i++) {
            const double r = g->r[i];
            const double exact = -expm1(-2.0 * r) / r - exp(-2.0 * r);
            err_v = fmax(err_v, fabs(v.f[i] - exact) / exact);
            nv.f[i] = 4.0 * M_PI * r * r * n.f[i] * v.f[i];
        }
        const double err_j = fabs(radial_integrate(&nv) / 0.625 - 1.0);
        printf("  %8.5f %7zu %12.3e %14.3e %12.3e\n", h, g->n, best, err_v, err_j);

        radial_function_free(&n);
        radial_function_free(&v);
        radial_function_free(&nv);
        radial_grid_free(g);
    }
    return 0;
}
