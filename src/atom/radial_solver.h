/* radial_solver.h -- one bound state of the radial Schroedinger / Kohn-Sham equation.
 *
 * Solves, in Hartree atomic units,
 *     -1/2 u''(r) + [ v(r) + l(l+1)/(2 r^2) ] u(r) = eps u(r),     u = r R(r),
 * the radial form of [S34] eqs. (1), (76) and [S35] eq. (2.14) with hbar = m = 1,
 * for the state with principal quantum number n (n - l - 1 nodes, [S35] sec. 2.2.2).
 *
 * Method [S35] secs. 1.3 and 2.3: Numerov integration in x = ln r, outward and
 * inward, matched at the classical turning point; bisection on the energy by
 * node counting, then the perturbative correction from the derivative jump.
 */
#ifndef TINYDFT_RADIAL_SOLVER_H
#define TINYDFT_RADIAL_SOLVER_H

#include "atom/radial_grid.h"

/* v:     potential on the grid (Hartree), including the nuclear -Z/r.
 * Z:     nuclear charge, used only for the small-r start u ~ r^{l+1}(1 - Z r/(l+1)).
 * n, l:  quantum numbers, n >= 1, 0 <= l < n.
 * e_guess: starting energy; ignored if outside the bracketing interval.
 * tol:   convergence threshold on the energy correction (Hartree). The correction
 *        divides by h^2/12, which amplifies rounding: measured noise ~3e-13 |eps|
 *        at h = 0.01, so tol below that cannot be reached (the solve aborts).
 * u:     output, length g->n, normalised: int u^2 dr = 1, positive near r = 0.
 * Returns the eigenvalue eps. Aborts (TD_ASSERT) if no bound state is found. */
double radial_solve(const radial_grid *g, const double *v, double Z, int n, int l,
                    double e_guess, double tol, double *u);

/* Number of sign changes of u on the grid; points with |u| <= 1e-12 max|u|
 * count as zero (rounding noise in the tails, see radial_solver.c). */
int radial_count_nodes(const radial_grid *g, const double *u);

#endif /* TINYDFT_RADIAL_SOLVER_H */
