/* radial_grid.c -- logarithmic radial grid and its integration rule.
 *
 * Grid [S35, eqs. (2.32)-(2.33)]: x = ln r is uniform, so r_i = r_min e^{i h}
 * with h = ln(r_max/r_min)/(n-1), and dr = r dx ("the dr/r ratio remains
 * thus constant"). The grid does not contain r = 0.
 *
 * Integration [S35, eq. (2.39)]: int_0^inf f(r) dr = int f(r(x)) r(x) dx,
 * written as the sum over grid points of f_i r_i h, as in the reference code
 * of [S35] (comment "\int f(r)dr => \sum_i f_i r_i Delta x").
 * Its accuracy is measured in tests/test_radial_grid.c.
 *
 * Running integral (radial_integrate_cumulative): composite Simpson rule
 * [S37] eq. (3.5.7), error -(b-a)/180 h^4 f^(4)(xi) [S37] eq. (3.5.8), applied
 * in x to the integrand f(r(x)) r(x), i.e. to f_i dr_i / h. Simpson needs an even
 * number of intervals, so the even points are summed from r_0 and the odd points
 * from r_1. The first interval [x_0, x_1] is integrated with the quadratic through
 * x_0, x_1, x_2 [derived]: int_{x_0}^{x_1} = h (5 y_0 + 8 y_1 - y_2)/12.
 * (Integrate the Lagrange quadratic over [0, h]; check: y = 1, t, t^2 with
 * t = x - x_0 give h, h^2/2, h^3/3.) It is exact for quadratics like Simpson,
 * local error O(h^4), so the odd points keep the O(h^4) of the even ones; the
 * test integrates a quadratic in x to rounding.
 */
#include "atom/radial_grid.h"

#include <math.h>
#include <stdlib.h>

#include "common/check.h"

radial_grid *radial_grid_alloc_log(size_t n, double r_min, double r_max)
{
    TD_ASSERT(n >= 2, "a grid needs at least two points");
    TD_ASSERT(r_min > 0.0 && r_min < r_max && isfinite(r_max),
              "need 0 < r_min < r_max < inf");

    radial_grid *g = malloc(sizeof *g);
    TD_ASSERT(g != NULL, "out of memory");
    g->n = n;
    g->_r_min = r_min;
    g->_r_max = r_max;
    g->r = malloc(n * sizeof *g->r);
    g->dr = malloc(n * sizeof *g->dr);
    TD_ASSERT(g->r != NULL && g->dr != NULL, "out of memory");

    const double h = log(r_max / r_min) / (double)(n - 1);
    for (size_t i = 0; i < n; i++) {
        g->r[i] = r_min * exp((double)i * h);
        g->dr[i] = g->r[i] * h; /* dr/di = r dx/di, [S35] eq. (2.33) */
    }
    g->r[n - 1] = r_max; /* remove the rounding of exp() at the last point */

    for (size_t i = 0; i + 1 < n; i++)
        TD_ASSERT(g->r[i] < g->r[i + 1], "grid must be strictly increasing");
    return g;
}

void radial_grid_free(radial_grid *g)
{
    if (g == NULL)
        return;
    free(g->r);
    free(g->dr);
    free(g);
}

double radial_grid_step(const radial_grid *g)
{
    TD_ASSERT(g != NULL && g->n >= 2, "invalid grid");
    return log(g->_r_max / g->_r_min) / (double)(g->n - 1);
}

radial_function radial_function_alloc(const radial_grid *g)
{
    TD_ASSERT(g != NULL && g->n >= 2, "invalid grid");
    radial_function rf = {g, calloc(g->n, sizeof(double))};
    TD_ASSERT(rf.f != NULL, "out of memory");
    return rf;
}

void radial_function_free(radial_function *rf)
{
    if (rf == NULL)
        return;
    free(rf->f);
    rf->f = NULL;
    rf->grid = NULL;
}

void radial_function_fill(radial_function *rf, double (*fn)(double r, const void *ctx),
                          const void *ctx)
{
    radial_function_check(rf);
    TD_ASSERT(fn != NULL, "NULL function");
    const radial_grid *g = rf->grid;
    for (size_t i = 0; i < g->n; i++) {
        rf->f[i] = fn(g->r[i], ctx);
        TD_ASSERT(isfinite(rf->f[i]), "fn returned a non-finite value");
    }
}

void radial_integrate_cumulative(const radial_function *f, radial_function *F)
{
    radial_function_check_same_grid(f, F);
    TD_ASSERT(f->f != F->f, "F must not alias f");
    const radial_grid *g = f->grid;
    TD_ASSERT(g->n >= 3, "the running integral needs at least 3 points");
    /* y_i h = f_i dr_i: the integrand in x times the step. */
#define YH(i) (f->f[(i)] * g->dr[(i)])
    F->f[0] = 0.0;
    F->f[1] = (5.0 * YH(0) + 8.0 * YH(1) - YH(2)) / 12.0;
    for (size_t i = 2; i < g->n; i++)
        F->f[i] = F->f[i - 2] + (YH(i - 2) + 4.0 * YH(i - 1) + YH(i)) / 3.0;
#undef YH
    TD_ASSERT(isfinite(F->f[g->n - 1]), "integral is not finite");
}

void radial_function_check(const radial_function *f)
{
    TD_ASSERT(f != NULL && f->grid != NULL && f->f != NULL,
              "radial_function not allocated (use radial_function_alloc)");
}

void radial_function_check_same_grid(const radial_function *a, const radial_function *b)
{
    radial_function_check(a);
    radial_function_check(b);
    TD_ASSERT(a->grid == b->grid, "radial functions live on different grids");
}

double radial_integrate(const radial_function *f)
{
    radial_function_check(f);
    const radial_grid *g = f->grid;
    double sum = 0.0;
    for (size_t i = 0; i < g->n; i++)
        sum += f->f[i] * g->dr[i];
    TD_ASSERT(isfinite(sum), "integral is not finite");
    return sum;
}
