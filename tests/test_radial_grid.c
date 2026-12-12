/* test_radial_grid.c -- the logarithmic grid and its integration rule. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "atom/radial_grid.h"
#include "test_util.h"

int main(int argc, char **argv)
{
    int verbose = (argc > 1 && strcmp(argv[1], "-v") == 0);
    const double r_min = exp(-8.0), r_max = 100.0;
    radial_grid *g = radial_grid_alloc_log(1261, r_min, r_max); /* h ~ 0.01 */
    const double h = radial_grid_step(g);

    /* End points and constant ratio r_{i+1}/r_i = e^h ([S35] eq. (2.33)).
     * 1e-12 relative: rounding of exp() only. */
    CHECK_CLOSE(g->r[0], r_min, 1e-15);
    CHECK_CLOSE(g->r[g->n - 1], r_max, 1e-12);
    for (size_t i = 0; i + 2 < g->n; i++)
        CHECK_CLOSE(g->r[i + 1] / g->r[i], exp(h), 1e-12);

    /* Integrals with known values:
     *   int 4 r^2 e^{-2r} dr = 1   (normalised hydrogen 1s, u^2)
     *   int r^4 e^{-r} dr = 4! = 24
     * The grid starts at r_min > 0, so the part of the integral on [0, r_min]
     * is missing: for 4 r^2 e^{-2r} it is about (4/3) r_min^3 = (4/3) e^{-24}
     * = 5.0e-11, which is the measured error (printed with -v). For r^4 e^{-r}
     * it is ~ r_min^5/5 ~ 1e-18. 1e-9: covers this truncation with margin;
     * any error from the sum rule itself would show up above it. */
    double *f = malloc(g->n * sizeof *f);
    for (size_t i = 0; i < g->n; i++)
        f[i] = 4.0 * g->r[i] * g->r[i] * exp(-2.0 * g->r[i]);
    double I1 = radial_integrate(g, f);
    for (size_t i = 0; i < g->n; i++)
        f[i] = pow(g->r[i], 4) * exp(-g->r[i]);
    double I2 = radial_integrate(g, f);
    if (verbose)
        printf("  int 4r^2e^-2r = %.15f (err %.1e); int r^4 e^-r = %.13f (rel err %.1e)\n",
               I1, fabs(I1 - 1.0), I2, fabs(I2 / 24.0 - 1.0));
    CHECK_CLOSE(I1, 1.0, 1e-9);
    CHECK_CLOSE(I2 / 24.0, 1.0, 1e-9);

    free(f);
    radial_grid_free(g);
    return TEST_REPORT("test_radial_grid");
}
