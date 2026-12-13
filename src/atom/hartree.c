/* hartree.c -- Hartree potential by two running integrals (option A of M2.2).
 *
 * [S35] eq. (6.32) computes the potential "by integration, using the Gauss
 * theorem", from V_0 = Q_tot/r_max at the last grid point; since
 * dV_H/dr = -Q(r)/r^2, V_H(r) = V_0 + int_r^{r_max} Q(s)/s^2 ds (Hartree units,
 * q_e^2 = 1). Integrated by parts [derived]: with d(-1/s) = ds/s^2 and
 * Q'(s) = 4 pi s^2 n(s), int_r^R Q/s^2 ds = Q(r)/r - Q(R)/R + int_r^R 4 pi s n ds,
 * which gives the two-integral form of [S34] eq. (58) (L = 0 term):
 *
 *     V_H(r_i) = Q_i / r_i + (P_total - P_i),
 *     Q_i = int_0^{r_i} 4 pi r^2 n dr,   P_i = int_{r_0}^{r_i} 4 pi r n dr,
 *
 * both running integrals by the composite Simpson rule in x = ln r
 * (radial_integrate_cumulative, [S37] eq. (3.5.7)), error O(h^4).
 *
 * The grid starts at r_0 > 0. The charge in [0, r_0] is added to Q as
 * (4 pi/3) r_0^3 n(r_0) [derived]: the density is smooth at the origin, so it is
 * nearly constant on [0, r_0]. For the grids used (r_0 ~ 3e-4/Z) this term is
 * ~5e-11 of the charge; for densities vanishing at the origin (l > 0 only) it is
 * an upper bound of that size. The charge beyond r_max is neglected: n must
 * have decayed there (checked).
 */
#define _XOPEN_SOURCE 700 /* M_PI */

#include "atom/hartree.h"

#include <math.h>

#include "common/check.h"

/* Tail check: 4 pi r_max^3 n(r_max) bounds the charge beyond r_max for a density
 * decaying faster than 1/r^3 within a length r_max. It must be below 1e-8 of the
 * total charge, well under the 1e-6 Ha accuracy targeted for the atoms (M2.5). */
#define TAIL_TOL 1e-8

/* Monotonicity check: V_H(r_{i+1}) <= V_H(r_i) + MONO_TOL * V_H(r_0). Near the
 * origin V_H is flat (V_H(r) ~ V_H(0) - (2 pi/3) n(0) r^2), so the true decrease
 * between neighbours is below rounding; MONO_TOL leaves room for the rounding of
 * the sums only (~1e-16 per term, accumulated over at most ~1e4 terms). */
#define MONO_TOL 1e-12

/* Checks shared by both methods: pre- and postconditions of radial_hartree(). */
static double check_density(const radial_function *rho)
{
    const radial_grid *g = rho->grid;
    const size_t N = g->n;
    double q = 0.0; /* rough charge, only for the tail check */
    for (size_t i = 0; i < N; i++) {
        TD_ASSERT(isfinite(rho->f[i]) && rho->f[i] >= 0.0, "density must be finite and >= 0");
        q += 4.0 * M_PI * g->r[i] * g->r[i] * rho->f[i] * g->dr[i];
    }
    const double rN = g->r[N - 1];
    TD_ASSERT(4.0 * M_PI * rN * rN * rN * rho->f[N - 1] <= TAIL_TOL * q,
              "density has not decayed at r_max: enlarge the grid");
    return q;
}

static void check_potential(const radial_function *v, double q)
{
    const radial_grid *g = v->grid;
    const size_t N = g->n;
    for (size_t i = 0; i + 1 < N; i++)
        TD_ASSERT(v->f[i + 1] <= v->f[i] + MONO_TOL * v->f[0], "V_H must not increase with r");
    /* V_H(r_max) r_max = Q: the quadratures differ (Simpson vs [S35] eq. (2.39)),
     * so allow 1e-8 relative, the size of the tail check. */
    TD_ASSERT(fabs(v->f[N - 1] * g->r[N - 1] - q) <= TAIL_TOL * q + 1e-300,
              "V_H(r_max) r_max must equal the electron count");
}

void radial_hartree(const radial_function *rho, radial_function *v_h)
{
    radial_function_check_same_grid(rho, v_h);
    const radial_grid *g = rho->grid;
    const size_t N = g->n;
    const double q = check_density(rho);

    radial_function a = radial_function_alloc(g), b = radial_function_alloc(g);
    radial_function Q = radial_function_alloc(g), P = radial_function_alloc(g);
    for (size_t i = 0; i < N; i++) {
        const double r = g->r[i];
        a.f[i] = 4.0 * M_PI * r * r * rho->f[i];
        b.f[i] = 4.0 * M_PI * r * rho->f[i];
    }
    radial_integrate_cumulative(&a, &Q);
    radial_integrate_cumulative(&b, &P);

    const double r0 = g->r[0];
    const double q_core = 4.0 * M_PI / 3.0 * r0 * r0 * r0 * rho->f[0]; /* [0, r_0] */
    for (size_t i = 0; i < N; i++)
        v_h->f[i] = (q_core + Q.f[i]) / g->r[i] + (P.f[N - 1] - P.f[i]);

    radial_function_free(&a);
    radial_function_free(&b);
    radial_function_free(&Q);
    radial_function_free(&P);
    check_potential(v_h, q);
}
