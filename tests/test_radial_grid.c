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

#define CUMUL_TOL 2.5e-7 /* 10 x the measured 2.4e-8, see test_cumulative() */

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

/* F_i = int_{r_0}^{r_i} r^4 e^{-r} dr, from the antiderivative
 * -e^{-r}(r^4 + 4r^3 + 12r^2 + 24r + 24) [derived: repeated integration by parts]. */
static double r4_exp_primitive(double r)
{
    return -exp(-r) * ((((r + 4.0) * r + 12.0) * r + 24.0) * r + 24.0);
}

/* Max abs error of the running integral of r^4 e^{-r} on [e^{-8}, 60], step ~h. */
static double cumulative_error(double h, int verbose)
{
    const double r_min = exp(-8.0), r_max = 60.0;
    radial_grid *g = radial_grid_alloc_log((size_t)(log(r_max / r_min) / h) + 1, r_min, r_max);
    radial_function f = radial_function_alloc(g), F = radial_function_alloc(g);
    radial_function_fill(&f, r4_exp, NULL);
    radial_integrate_cumulative(&f, &F);
    double err = 0.0;
    for (size_t i = 0; i < g->n; i++)
        err = fmax(err, fabs(F.f[i] - (r4_exp_primitive(g->r[i]) - r4_exp_primitive(r_min))));
    if (verbose)
        printf("  running int r^4 e^-r: h = %.4f  N = %5zu  max abs err = %.3e (of 24)\n",
               h, g->n, err);
    radial_function_free(&f);
    radial_function_free(&F);
    radial_grid_free(g);
    return err;
}

/* (a + b x + c x^2)/r with x = ln r: the integrand in x is a quadratic, which
 * Simpson's rule and the first-interval formula integrate exactly. */
static double quad_in_x(double r, const void *ctx)
{
    (void)ctx;
    const double x = log(r);
    return (1.0 - 0.5 * x + 0.25 * x * x) / r;
}

static double quad_in_x_primitive(double x)
{
    return x - 0.25 * x * x + x * x * x / 12.0;
}

static void test_cumulative(int verbose)
{
    /* Exactness on a quadratic in x: only rounding remains. The values reach
     * ~|x|^3/12 ~ 40, so 1e-12 absolute is ~1e-14 relative: a few roundings. */
    radial_grid *g = radial_grid_alloc_log(101, exp(-8.0), exp(2.0)); /* h = 0.1 */
    radial_function f = radial_function_alloc(g), F = radial_function_alloc(g);
    radial_function_fill(&f, quad_in_x, NULL);
    radial_integrate_cumulative(&f, &F);
    double err = 0.0;
    for (size_t i = 0; i < g->n; i++)
        err = fmax(err, fabs(F.f[i] - (quad_in_x_primitive(log(g->r[i])) - quad_in_x_primitive(-8.0))));
    if (verbose)
        printf("  running int, quadratic in x: max abs err = %.3e\n", err);
    CHECK(err < 1e-12);
    radial_function_free(&f);
    radial_function_free(&F);
    radial_grid_free(g);

    /* O(h^4) [S37] eq. (3.5.8): the error ratio between h and h/2 is ~16.
     * [12, 20] as for the Numerov test. Absolute tolerance at h = 0.01: the
     * measured error times ~10 (measured 2026-12-12, printed with -v). */
    const double e1 = cumulative_error(0.02, verbose), e2 = cumulative_error(0.01, verbose);
    if (verbose)
        printf("  running int: error ratio (h = 0.02 / 0.01) = %.2f\n", e1 / e2);
    CHECK(e1 / e2 > 12.0 && e1 / e2 < 20.0);
    CHECK(e2 < CUMUL_TOL);
}

/* The running integral must refuse to overwrite its input. */
static void cumulative_alias(void)
{
    radial_grid *g = radial_grid_alloc_log(100, 1e-3, 10.0);
    radial_function f = radial_function_alloc(g);
    radial_integrate_cumulative(&f, &f);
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

    test_cumulative(verbose);

    /* Grid-consistency invariants (review of PR #3). */
    CHECK(aborts(mix_grids));
    CHECK(aborts(integrate_unallocated));
    CHECK(aborts(fill_nan));
    CHECK(aborts(cumulative_alias));
    radial_grid_free(g);
    return TEST_REPORT("test_radial_grid");
}
