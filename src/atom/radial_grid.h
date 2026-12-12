/* radial_grid.h -- radial mesh for the spherical atom (milestone M2).
 *
 * The grid formula and the integration rule are chosen, with their sources,
 * in the M2 pull request that implements this module.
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

radial_grid *radial_grid_alloc_log(size_t n, double r_min, double r_max);
void         radial_grid_free(radial_grid *g);

/* Integral of f(r) dr over the grid; f has length g->n. */
double radial_integrate(const radial_grid *g, const double *f);

#endif /* TINYDFT_RADIAL_GRID_H */
