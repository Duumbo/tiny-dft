/* radial_methods.c -- cost and accuracy of the two radial solvers.
 *
 * Hydrogen (Z = 1), the 3 lowest s states (1s, 2s, 3s) with their orbitals,
 * on log grids x_min = -8, r_max = 100 with decreasing step h, by
 *   numerov  radial_solve(), one call per state            (radial_solver.c)
 *   tridiag  finite differences + LAPACK dstevr, 3 states  (radial_fd.c)
 *   dense    finite differences + LAPACK dsyev, all states (radial_fd.c), N <= 2600
 * Output (stdout): plain-text table, one line per (h, method):
 *   h  N  method  time_s  max_rel_err
 * time_s: wall time, best of 3 runs. max_rel_err: max over the 3 states of
 * |eps - eps_exact|/|eps_exact|, eps_exact = -1/(2 n^2) [S36] eq. 18.39.35.
 *
 * Run with OPENBLAS_NUM_THREADS=1 so that LAPACK and Numerov both use one core.
 */
#define _POSIX_C_SOURCE 200809L

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "atom/radial_fd.h"
#include "atom/radial_grid.h"
#include "atom/radial_solver.h"

enum { NSTATES = 3, REPEAT = 3 };
static const size_t DENSE_MAX_N = 2600; /* 2600^2 doubles = 54 MB, a few s per dsyev */

static double now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static double minus_one_over_r(double r, const void *ctx)
{
    (void)ctx;
    return -1.0 / r; /* hydrogen, Z = 1 */
}

static double max_rel_err(const double *eps)
{
    double worst = 0.0;
    for (int k = 0; k < NSTATES; k++) {
        double exact = -1.0 / (2.0 * (k + 1) * (k + 1));
        worst = fmax(worst, fabs(eps[k] - exact) / fabs(exact));
    }
    return worst;
}

int main(void)
{
    printf("# tiny-dft radial_methods: hydrogen 1s, 2s, 3s with orbitals; x_min = -8, r_max = 100\n");
    printf("# %-9s %7s %-8s %12s %12s\n", "h", "N", "method", "time_s", "max_rel_err");
    const double r_min = exp(-8.0), r_max = 100.0;

    for (double h = 0.04; h > 0.0005; h /= 2.0) {
        const size_t n = (size_t)(log(r_max / r_min) / h) + 1;
        radial_grid *g = radial_grid_alloc_log(n, r_min, r_max);
        radial_function v = radial_function_alloc(g);
        radial_orbital orb[NSTATES];
        for (int k = 0; k < NSTATES; k++)
            orb[k] = (radial_orbital){.s = {1.0, k + 1, 0}, .u = radial_function_alloc(g)};
        radial_function_fill(&v, minus_one_over_r, NULL);

        for (int method = 0; method < 3; method++) {
            if (method == 2 && n > DENSE_MAX_N)
                continue;
            double eps[NSTATES], best = INFINITY;
            for (int rep = 0; rep < REPEAT; rep++) {
                double t0 = now();
                if (method == 0) {
                    for (int k = 0; k < NSTATES; k++) {
                        orb[k].eps = 0.0; /* no head start from the previous run */
                        radial_solve(&v, 1.0, &orb[k], 1e-10);
                    }
                } else {
                    radial_fd_solve(&v, 0, NSTATES,
                                    method == 1 ? RADIAL_FD_TRIDIAG : RADIAL_FD_DENSE, orb);
                }
                best = fmin(best, now() - t0);
                for (int k = 0; k < NSTATES; k++)
                    eps[k] = orb[k].eps;
            }
            static const char *name[3] = {"numerov", "tridiag", "dense"};
            printf("  %-9.6f %7zu %-8s %12.4e %12.3e\n", radial_grid_step(g),
                   n, name[method], best, max_rel_err(eps));
            fflush(stdout);
        }
        for (int k = 0; k < NSTATES; k++)
            radial_function_free(&orb[k].u);
        radial_function_free(&v);
        radial_grid_free(g);
    }
    return 0;
}
