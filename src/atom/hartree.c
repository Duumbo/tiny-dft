/* hartree.c -- Hartree potential by Numerov integration of the radial Poisson
 * equation (option B of M2.2).
 *
 * Equation. Poisson's equation, nabla^2 V_H = -4 pi n ([S35] eq. (1.23) in one
 * dimension; Hartree units). For a spherical V_H the Laplacian is
 * (1/r) d^2(r V_H)/dr^2 (the l = 0 case of the reduction [S35] eqs. (2.8)-(2.14),
 * chi = r R), so U = r V_H solves
 *
 *     U''(r) = -4 pi r n(r),   U(0) = 0,   U(r) -> Q = int 4 pi r^2 n dr  (r -> inf).
 *
 * Log grid. As for the Schroedinger equation ([S35] eqs. (2.34)-(2.35)), set
 * x = ln r and y = U / sqrt(r); the first derivative disappears and [derived]
 *
 *     y''(x) = y/4 - 4 pi r^{5/2} n,
 *
 * (with r = e^x, U = e^{x/2} y: dU/dr = e^{-x/2} (y' + y/2) and
 * d^2U/dr^2 = e^{-3x/2} (y'' - y/4), so y'' = y/4 + r^{3/2} U''),
 *
 * which is [S35] eq. (1.22) with g = -1/4 and s = -4 pi r^{5/2} n, integrated by
 * Numerov's formula with source term [S35] eq. (1.30), error O(h^4) per step
 * ([S35] eq. (1.29): O[(dx)^6] locally).
 *
 * Boundary conditions [derived]. The homogeneous solutions are U = 1 and U = r.
 * Near the origin U = V_H(0) r - (2 pi/3) n(0) r^3 + ..., with V_H(0) unknown.
 * Outward integration from the particular solution U_p = -(2 pi/3) n(0) r^3
 * (no linear term) gives U_p on the whole grid; then U = U_p + a r, and a is
 * fixed by U(r_max) = Q, i.e. V_H(r_max) = Q/r_max: the density has decayed
 * (checked), so outside r_max the potential is that of a point charge.
 * Outward integration is stable here: the growing homogeneous solution is
 * U = r (y = e^{x/2}), which the a r term removes exactly; U = 1 decays in y.
 *
 * Q uses the integration rule of the grid ([S35] eq. (2.39), radial_integrate)
 * plus the charge in [0, r_0], (4 pi/3) r_0^3 n(r_0) [derived]: the density is
 * nearly constant there (~5e-11 of the charge for r_0 ~ 3e-4/Z).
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
 * between neighbours is below rounding; MONO_TOL leaves room for rounding only. */
#define MONO_TOL 1e-12

/* Checks shared by both methods: pre- and postconditions of radial_hartree(). */
static double check_density(const radial_function *rho)
{
    const radial_grid *g = rho->grid;
    const size_t N = g->n;
    double q = 0.0; /* charge by [S35] eq. (2.39), as radial_integrate() */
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
    TD_ASSERT(fabs(v->f[N - 1] * g->r[N - 1] - q) <= TAIL_TOL * q + 1e-300,
              "V_H(r_max) r_max must equal the electron count");
}

void radial_hartree(const radial_function *rho, radial_function *v_h)
{
    radial_function_check_same_grid(rho, v_h);
    const radial_grid *g = rho->grid;
    const size_t N = g->n;
    TD_ASSERT(N >= 3, "need at least 3 grid points");
    const double *r = g->r, *n = rho->f;
    const double h = radial_grid_step(g);
    const double r0 = r[0];
    const double q = check_density(rho) + 4.0 * M_PI / 3.0 * r0 * r0 * r0 * n[0];

    /* Numerov, [S35] eq. (1.30), with g = -1/4 (constant, so f is too). */
    const double f = 1.0 - h * h / 48.0;
    double *y = v_h->f; /* y, then U, then V_H, in place */
#define S(i) (-4.0 * M_PI * pow(r[(i)], 2.5) * n[(i)])
    y[0] = -2.0 * M_PI / 3.0 * n[0] * pow(r[0], 2.5); /* U_p / sqrt(r) */
    y[1] = -2.0 * M_PI / 3.0 * n[0] * pow(r[1], 2.5);
    for (size_t i = 1; i + 1 < N; i++)
        y[i + 1] = ((12.0 - 10.0 * f) * y[i] - f * y[i - 1]
                    + h * h / 12.0 * (S(i + 1) + 10.0 * S(i) + S(i - 1))) / f;
#undef S

    /* U_p = sqrt(r) y; U = U_p + a r with U(r_max) = Q; V_H = U / r. */
    const double a = (q - sqrt(r[N - 1]) * y[N - 1]) / r[N - 1];
    for (size_t i = 0; i < N; i++)
        v_h->f[i] = y[i] / sqrt(r[i]) + a;

    check_potential(v_h, q);
}
