/* radial_grid.h -- logarithmic radial mesh for the spherical atom (milestone M2),
 * and functions sampled on it.
 *
 * r_i = r_min e^{i h}, h = ln(r_max/r_min)/(n-1): uniform in x = ln r
 * [S35, eqs. (2.32)-(2.33)]. Integration rule: see radial_grid.c.
 */
#ifndef TINYDFT_RADIAL_GRID_H
#define TINYDFT_RADIAL_GRID_H

#include <stddef.h>

typedef struct {
    size_t  n;       /* number of points, n >= 2 */
    double  _r_min;  /* parameters the grid was built from, kept for output */
    double  _r_max;  /*   and checks: 0 < _r_min < _r_max                   */
    double *r;       /* r[i], strictly increasing, r[0] > 0; length n       */
    double *dr;      /* dr/di at each point (Jacobian), > 0; length n       */
} radial_grid;

/* A function sampled on a radial grid: f[i] = f(grid->r[i]), length grid->n.
 * The grid is borrowed and must outlive the function. Because the values are
 * always allocated from their grid, a length mismatch cannot happen; functions
 * that combine several radial_functions check that they share the same grid. */
typedef struct {
    const radial_grid *grid;
    double            *f;
} radial_function;

radial_grid *radial_grid_alloc_log(size_t n, double r_min, double r_max);
void         radial_grid_free(radial_grid *g);

/* Uniform step h in x = ln r. */
double radial_grid_step(const radial_grid *g);

/* Zero-initialised function on grid g; free with radial_function_free(). */
radial_function radial_function_alloc(const radial_grid *g);
void            radial_function_free(radial_function *rf);

/* Set rf->f[i] = fn(r_i, ctx) for every grid point, for analytic functions
 * (tests, apps, model potentials). ctx carries fn's parameters (e.g. a
 * charge Z); it is passed through untouched and may be NULL. The values must
 * be finite (checked). Not meant for the solver's inner loops, where the
 * arguments would lose their types behind the void pointer. */
void radial_function_fill(radial_function *rf, double (*fn)(double r, const void *ctx),
                          const void *ctx);

/* Integral of f(r) dr over its grid. */
double radial_integrate(const radial_function *f);

/* Running integral F_i = int_{r_0}^{r_i} f(r) dr for every grid point, on f's
 * grid (F must be a different array from f). Composite Simpson rule in x = ln r,
 * error O(h^4); see radial_grid.c. Needs at least 3 points. */
void radial_integrate_cumulative(const radial_function *f, radial_function *F);

/* Checks shared by every function taking a radial_function (TD_ASSERT). */
void radial_function_check(const radial_function *f);
void radial_function_check_same_grid(const radial_function *a, const radial_function *b);

#endif /* TINYDFT_RADIAL_GRID_H */
