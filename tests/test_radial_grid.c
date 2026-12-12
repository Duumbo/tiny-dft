/* test_radial_grid.c -- the logarithmic grid, its integration rule, and
 * radial_function (values tied to their grid). */
#define _POSIX_C_SOURCE 200809L

#include <math.h>
#include <signal.h>
#include <sys/wait.h>
#include <unistd.h>
#include <stdlib.h>
#include <string.h>

#include "atom/radial_grid.h"
#include "test_util.h"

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

/* Two functions on two different grids (of the same size) must be refused. */
static void mix_grids(void)
{
    radial_grid *g1 = radial_grid_alloc_log(100, 1e-3, 10.0);
    radial_grid *g2 = radial_grid_alloc_log(100, 1e-3, 10.0);
    radial_function a = radial_function_alloc(g1), b = radial_function_alloc(g2);
    radial_function_check_same_grid(&a, &b);
}

/* An unallocated function must be refused. */
static void integrate_unallocated(void)
{
    radial_function f = {0};
    radial_integrate(&f);
}

/* Integrands for radial_function_fill(). */
static double density_1s(double r, const void *ctx)
{
    (void)ctx;
    return 4.0 * r * r * exp(-2.0 * r);
}

static double r4_exp(double r, const void *ctx)
{
    (void)ctx;
    return pow(r, 4) * exp(-r);
}

static double make_nan(double r, const void *ctx)
{
    (void)r;
    (void)ctx;
    return NAN;
}

/* radial_function_fill must refuse non-finite values. */
static void fill_nan(void)
{
    radial_grid *g = radial_grid_alloc_log(100, 1e-3, 10.0);
    radial_function f = radial_function_alloc(g);
    radial_function_fill(&f, make_nan, NULL);
}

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
    radial_function f = radial_function_alloc(g);
    radial_function_fill(&f, density_1s, NULL);
    double I1 = radial_integrate(&f);
    radial_function_fill(&f, r4_exp, NULL);
    double I2 = radial_integrate(&f);
    CHECK(f.f[7] == r4_exp(g->r[7], NULL)); /* fill evaluates at the grid points */
    if (verbose)
        printf("  int 4r^2e^-2r = %.15f (err %.1e); int r^4 e^-r = %.13f (rel err %.1e)\n",
               I1, fabs(I1 - 1.0), I2, fabs(I2 / 24.0 - 1.0));
    CHECK_CLOSE(I1, 1.0, 1e-9);
    CHECK_CLOSE(I2 / 24.0, 1.0, 1e-9);

    radial_function_free(&f);
    CHECK(f.f == NULL && f.grid == NULL); /* free resets the handle */

    /* Grid-consistency invariants (review of PR #3). */
    CHECK(aborts(mix_grids));
    CHECK(aborts(integrate_unallocated));
    CHECK(aborts(fill_nan));
    radial_grid_free(g);
    return TEST_REPORT("test_radial_grid");
}
