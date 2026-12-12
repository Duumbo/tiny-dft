/* radial_solver.c -- Numerov shooting for one radial bound state.
 *
 * Equations (Hartree units, hbar = m = 1; [S35] writes them with hbar and m
 * explicit, and its code uses Rydberg units -- converted here):
 *
 *   change of variable  x = ln r,  y(x) = u(r)/sqrt(r)          [S35] eqs. (2.32), (2.34)
 *   radial equation     y'' = -g(x) y,
 *                       g = 2 r^2 (E - v(r)) - (l + 1/2)^2       [S35] eq. (2.36), hbar = m = 1
 *   Numerov             f_i = 1 + g_i h^2/12                      [S35] eq. (1.32)
 *                       y_{i+1} = [(12 - 10 f_i) y_i - f_{i-1} y_{i-1}] / f_{i+1}
 *                                                                 [S35] eq. (1.33)
 *   normalisation       int u^2 dr = sum_i y_i^2 r_i^2 h = 1      [S35] eqs. (2.13), (2.39)
 *   energy correction   de = (1/2) (12/h^2) ycusp^2 h dfcusp       [S35] eqs. (2.37)-(2.40)
 *                       and the code printed in [S35] sec. 2.3.2 (Rydberg there:
 *                       hbar^2/2m = 1; here hbar^2/2m = 1/2, hence the factor 1/2).
 */
#include "atom/radial_solver.h"

#include <math.h>
#include <stdlib.h>

#include "common/check.h"

enum { MAX_ITER = 1000 };

/* Decay safeguard (not from [S35]; a design choice of tiny-dft): inward
 * integration starts where sum_i kappa_i dr_i, accumulated from the turning
 * point with kappa = sqrt(2 (v + l(l+1)/(2r^2) - E)), exceeds TAIL_EXPONENT.
 * Beyond that point u is set to 0. Without it, starting at r_max makes the
 * inward solution grow like exp(kappa (r_max - r)) and overflow for deep
 * states (e.g. 1s of Z = 10 on r_max = 100 bohr: exp(~450)). exp(-60) ~ 1e-26
 * is far below double precision relative to the orbital's maximum. */
static const double TAIL_EXPONENT = 60.0;

int radial_count_nodes(const radial_function *uf)
{
    radial_function_check(uf);
    const double *u = uf->f;
    const size_t N = uf->grid->n;
    /* A node is a sign change between consecutive SIGNIFICANT samples: the
     * zero itself usually lies between two grid points and is never sampled.
     * Samples with |u| <= 1e-12 max|u| are not significant and are skipped,
     * so the comparison is with the last significant sample before them.
     * This makes rounding noise harmless: LAPACK eigenvectors (radial_fd.c)
     * carry noise of ~1e-16 max|u| in the far tail, whose random signs would
     * otherwise count as nodes, and noise around a true node cannot count
     * that node twice. Measured 2026-12-12: real nodes have neighbouring
     * samples with |u| >= 1e-4 max|u|, far above the threshold. */
    double umax = 0.0;
    for (size_t i = 0; i < N; i++)
        umax = fmax(umax, fabs(u[i]));
    const double eps = 1e-12 * umax;
    int nodes = 0;
    double prev = 0.0;
    for (size_t i = 0; i < N; i++) {
        if (fabs(u[i]) <= eps)
            continue;
        if (prev != 0.0 && (u[i] > 0.0) != (prev > 0.0))
            nodes++;
        prev = u[i];
    }
    return nodes;
}

void radial_solve(const radial_function *vf, double Z, radial_orbital *orb, double tol)
{
    TD_ASSERT(orb != NULL, "NULL orbital");
    radial_function_check_same_grid(vf, &orb->u);
    const radial_grid *g = vf->grid;
    const double *v = vf->f;
    double *u = orb->u.f;
    const int n = orb->s.n, l = orb->s.l;
    const double e_guess = orb->eps;
    TD_ASSERT(g->n >= 10, "grid too small");
    TD_ASSERT(n >= 1 && l >= 0 && l < n, "need n >= 1 and 0 <= l < n");
    TD_ASSERT(Z > 0.0, "the small-r start assumes a nuclear charge Z > 0");
    TD_ASSERT(tol > 0.0, "tolerance must be positive");

    const size_t N = g->n;
    const double *r = g->r;
    const double h = radial_grid_step(g);
    const double ddx12 = h * h / 12.0;
    const double lh2 = (l + 0.5) * (l + 0.5);
    const int target = n - l - 1; /* nodes, [S35] sec. 2.2.2 */

    double *f = malloc(N * sizeof *f);
    TD_ASSERT(f != NULL, "out of memory");
    double *y = u; /* y is computed in place of u, converted at the end */

    /* Energy window: E lies between the minimum of the effective potential
     * (centrifugal term in the (l+1/2)^2 form of eq. (2.36)) and v at r_max;
     * same choice as the [S35] code (elw = minval(sqlhf/r2+vpot), eup = vpot(mesh)),
     * converted to Hartree. */
    double elw = INFINITY;
    for (size_t i = 0; i < N; i++) {
        TD_ASSERT(isfinite(v[i]), "potential must be finite on the grid");
        double veff = lh2 / (2.0 * r[i] * r[i]) + v[i];
        if (veff < elw)
            elw = veff;
    }
    double eup = v[N - 1];
    TD_ASSERT(elw < eup, "no bound state possible in this potential on this grid");
    double e = (e_guess > elw && e_guess < eup) ? e_guess : 0.5 * (elw + eup);

    int converged = 0;
    for (int iter = 0; iter < MAX_ITER && !converged; iter++) {
        /* Classical turning point: last sign change of g, i.e. where E equals
         * the effective potential ([S35] sec. 1.3.2: "where V(x_cl) = E"). The
         * [S35] code tests the sign before turning g into f = 1 + g h^2/12;
         * f itself stays positive for small h. */
        size_t icl = 0;
        double g_prev = 0.0;
        for (size_t i = 0; i < N; i++) {
            const double gi = 2.0 * r[i] * r[i] * (e - v[i]) - lh2;
            f[i] = 1.0 + ddx12 * gi;
            if (i > 0 && (gi < 0.0) != (g_prev < 0.0))
                icl = i;
            g_prev = gi;
        }
        if (icl == 0) { /* classically forbidden everywhere: E too low */
            elw = e;
            e = 0.5 * (elw + eup);
            continue;
        }
        if (icl >= N - 3) { /* turning point at the grid edge: E too high */
            eup = e;
            e = 0.5 * (elw + eup);
            continue;
        }

        /* Outward integration from u ~ r^{l+1} (1 - Z r/(l+1)).
         * Leading power r^{l+1}: [S35] eq. (2.21). The correction is derived:
         * put u = r^{l+1}(1 + a r) into u'' = [l(l+1)/r^2 - 2Z/r - 2E] u; the
         * r^l terms give 2(l+1) a = -2Z, so a = -Z/(l+1). The [S35] code uses
         * the same start (1 - 2 Z r/(2l+2) in Rydberg units: lengths are equal). */
        for (size_t i = 0; i < 2; i++)
            y[i] = pow(r[i], l + 1) * (1.0 - Z * r[i] / (l + 1.0)) / sqrt(r[i]);
        for (size_t i = 1; i < icl; i++)
            y[i + 1] = ((12.0 - 10.0 * f[i]) * y[i] - f[i - 1] * y[i - 1]) / f[i + 1];

        int nodes = 0; /* no nodes in the forbidden region, [S35] sec. 1.3.2 */
        for (size_t i = 0; i < icl; i++)
            if ((y[i] > 0.0) != (y[i + 1] > 0.0))
                nodes++;
        if (nodes != target) { /* bisection by node count, [S35] sec. 1.3.1 */
            if (nodes > target)
                eup = e;
            else
                elw = e;
            e = 0.5 * (elw + eup);
            continue;
        }
        const double y_icl = y[icl];

        /* Inward integration, starting where the tail is negligible. */
        size_t imax = N - 1;
        double expo = 0.0;
        for (size_t i = icl + 1; i < N; i++) {
            double k2 = 2.0 * (v[i] - e) + l * (l + 1.0) / (r[i] * r[i]);
            expo += sqrt(k2 > 0.0 ? k2 : 0.0) * g->dr[i];
            if (expo > TAIL_EXPONENT) {
                imax = i;
                break;
            }
        }
        if (imax < icl + 2)
            imax = icl + 2;
        for (size_t i = imax + 1; i < N; i++)
            y[i] = 0.0;
        y[imax] = h; /* [S35] code: y(mesh) = dx */
        y[imax - 1] = (12.0 - 10.0 * f[imax]) * y[imax] / f[imax - 1];
        for (size_t i = imax - 1; i > icl; i--)
            y[i - 1] = ((12.0 - 10.0 * f[i]) * y[i] - f[i + 1] * y[i + 1]) / f[i - 1];

        /* Match the inward part to the outward value at icl. */
        TD_ASSERT(y[icl] != 0.0 && isfinite(y[icl]), "inward solution vanished at the matching point");
        const double fac = y_icl / y[icl];
        for (size_t i = icl; i <= imax; i++)
            y[i] *= fac;

        double norm = 0.0;
        for (size_t i = 0; i < N; i++)
            norm += y[i] * y[i] * r[i] * r[i] * h;
        TD_ASSERT(norm > 0.0 && isfinite(norm), "cannot normalise");
        const double s = 1.0 / sqrt(norm);
        for (size_t i = 0; i < N; i++)
            y[i] *= s;

        /* Derivative jump at icl -> energy correction ([S35] sec. 2.3.2). */
        const size_t i = icl;
        const double ycusp = (y[i - 1] * f[i - 1] + f[i + 1] * y[i + 1] + 10.0 * f[i] * y[i]) / 12.0;
        const double dfcusp = f[i] * (y[i] / ycusp - 1.0);
        const double de = 0.5 * dfcusp / ddx12 * ycusp * ycusp * h;
        if (de > 0.0)
            elw = e;
        if (de < 0.0)
            eup = e;
        e = fmin(fmax(e + de, elw), eup); /* [S35] code: e = max(min(e+de,eup),elw) */
        /* Converged when the correction is below tol, or when the bracket
         * [elw, eup] is narrower than tol: near convergence de is rounding
         * noise of order 1e-14 |e|, which can stay above a tight tol. */
        converged = fabs(de) < tol || (eup - elw) < tol;
    }
    free(f);
    TD_ASSERT(converged, "radial_solve did not converge: check the grid and the potential");

    /* Back to u = sqrt(r) y. */
    double umax = 0.0;
    for (size_t i = 0; i < N; i++) {
        u[i] = sqrt(r[i]) * y[i];
        if (fabs(u[i]) > umax)
            umax = fabs(u[i]);
    }

    /* Post-conditions. */
    radial_function u2 = radial_function_alloc(g);
    for (size_t i = 0; i < N; i++)
        u2.f[i] = u[i] * u[i];
    /* 1e-10: the same sum as the normalisation above, so only rounding remains. */
    TD_ASSERT_CLOSE(radial_integrate(&u2), 1.0, 1e-10, "orbital not normalised");
    radial_function_free(&u2);
    TD_ASSERT(u[0] > 0.0, "sign convention: u > 0 near the origin");
    TD_ASSERT(radial_count_nodes(&orb->u) == target, "converged to a state with the wrong number of nodes");
    /* 1e-2: a tail larger than 1% of the maximum at r_max means the grid
     * truncates the state; the user must increase r_max. */
    TD_ASSERT(fabs(u[N - 1]) < 1e-2 * umax, "state not contained in the grid: increase r_max");
    orb->eps = e;
}
