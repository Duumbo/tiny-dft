/* xc_lda.c -- LDA exchange-correlation energy and potential (milestone M2.3).
 *
 * Hartree atomic units. Density parameter r_s = (3 / (4 pi n))^{1/3}
 * ([S05] eq. (C1); [S08] NIST eq. 2).
 *
 * Potential. v_xc = d(n eps_xc)/dn ([S02] eq. (2.7); [S08] NIST eq. 11). Since
 * n is proportional to r_s^{-3}, d/dn = -(r_s / (3n)) d/dr_s and [derived]
 *
 *     v_xc = eps_xc - (r_s / 3) d eps_xc / d r_s,
 *
 * the same operator as [S05] eq. (C4). Every functional below supplies eps and
 * d eps / d r_s; the potential is formed once, in xc_lda_eval().
 *
 * Low densities. Below XC_N_MIN (the outer edge of an atom, n = 0 included) eps_xc
 * and v_xc are set to 0. Both tend to 0 as r_s -> inf, but the VWN terms cancel
 * there down to O(1/r_s), and the rounding of that cancellation grows with r_s:
 * measured 2026-12-12 against long double, the relative error of eps_c is < 1e-8
 * up to r_s = 1e9 (n ~ 2e-28), 1e-4 at r_s = 1e13 and the sign flips at r_s ~ 1e19.
 * (The Pade denominator also overflows near n ~ 1e-300.) At n = 1e-30 (r_s ~ 6e9)
 * |v_xc| < 1e-10 Ha and n eps_xc < 1e-40 Ha/bohr^3: nothing physical depends on
 * these points.
 */
#define _XOPEN_SOURCE 700 /* M_PI */

#include "common/xc_lda.h"

#include <math.h>

#include "common/check.h"

#define XC_N_MIN 1e-30 /* see the header comment: low densities */

/* Exchange of the uniform gas. The potential is [S02] eq. (2.19),
 * mu_x = -(1/pi)(3 pi^2 n)^{1/3}; its energy per electron is [derived]
 * eps_x = (3/4) mu_x = -(3/4)(3/pi)^{1/3} n^{1/3} = -(3/4)(9/(4 pi^2))^{1/3} / r_s,
 * = -0.45816529328314 / r_s. */
static void exchange(double rs, double *eps, double *deps)
{
    const double cx = 0.75 * cbrt(9.0 / (4.0 * M_PI * M_PI));
    *eps = -cx / rs;
    *deps = cx / (rs * rs);
}

/* VWN correlation, the fit to Ceperley-Alder ("VWN5" in libxc), paramagnetic
 * parameters in Hartree, as printed on the NIST page [S08] (eq. 6 and the
 * "Paramagnetic" line of its table); the same four numbers in libxc [S33]
 * maple/vwn.mpl. With x = r_s^{1/2}, X(x) = x^2 + b x + c, Q = (4c - b^2)^{1/2}:
 *
 *   eps_c = A { ln(x^2/X) + (2b/Q) atan(Q/(2x+b))
 *               - (b x0 / X(x0)) [ ln((x-x0)^2/X) + (2(b+2x0)/Q) atan(Q/(2x+b)) ] }.
 *
 * Derivative [derived]: d/dx atan(Q/(2x+b)) = -2Q/((2x+b)^2 + Q^2) = -Q/(2X)
 * (because (2x+b)^2 + Q^2 = 4X), so
 *
 *   d eps_c/dx = A { 2/x - (2x+b)/X - b/X
 *                    - (b x0/X(x0)) [ 2/(x-x0) - (2x+b)/X - (b+2x0)/X ] },
 *
 * and d eps_c/d r_s = (d eps_c/dx) / (2x). */
static void vwn_correlation(double rs, double *eps, double *deps)
{
    const double A = 0.0310907, x0 = -0.10498, b = 3.72744, c = 12.9352;
    const double Q = sqrt(4.0 * c - b * b);
    const double x = sqrt(rs);
    const double X = x * x + b * x + c, X0 = x0 * x0 + b * x0 + c;
    const double at = atan(Q / (2.0 * x + b));
    const double k = b * x0 / X0;

    *eps = A * (log(x * x / X) + 2.0 * b / Q * at
                - k * (log((x - x0) * (x - x0) / X) + 2.0 * (b + 2.0 * x0) / Q * at));
    const double dx = A * (2.0 / x - (2.0 * x + b) / X - b / X
                           - k * (2.0 / (x - x0) - (2.0 * x + b) / X - (b + 2.0 * x0) / X));
    *deps = dx / (2.0 * x);
}

/* GTH Pade fit of exchange + correlation together, [S06] Appendix (constants
 * there; identical in libxc [S33] lda_xc_teter93.mpl):
 *
 *   eps_xc = -(a0 + a1 r_s + a2 r_s^2 + a3 r_s^3) / (b1 r_s + b2 r_s^2 + b3 r_s^3 + b4 r_s^4).
 *
 * The potential is not printed in [S06]; it follows from the operator above
 * [derived], with d eps/d r_s = -(P' D - P D') / D^2. */
static void gth_pade(double rs, double *eps, double *deps)
{
    const double a0 = 0.4581652932831429, a1 = 2.217058676663745,
                 a2 = 0.7405551735357053, a3 = 0.01968227878617998;
    const double b1 = 1.0, b2 = 4.504130959426697,
                 b3 = 1.110667363742916, b4 = 0.02359291751427506;
    const double P = a0 + rs * (a1 + rs * (a2 + rs * a3));
    const double dP = a1 + rs * (2.0 * a2 + rs * 3.0 * a3);
    const double D = rs * (b1 + rs * (b2 + rs * (b3 + rs * b4)));
    const double dD = b1 + rs * (2.0 * b2 + rs * (3.0 * b3 + rs * 4.0 * b4));
    *eps = -P / D;
    *deps = -(dP * D - P * dD) / (D * D);
}

void xc_lda_eval(xc_kind kind, size_t n, const double *rho, double *eps_xc, double *v_xc)
{
    TD_ASSERT(rho != NULL && eps_xc != NULL && v_xc != NULL, "NULL array");
    TD_ASSERT(kind == XC_LDA_VWN || kind == XC_LDA_GTH_PADE, "unknown xc_kind");
    for (size_t i = 0; i < n; i++) {
        TD_ASSERT(isfinite(rho[i]) && rho[i] >= 0.0, "density must be finite and >= 0");
        if (rho[i] < XC_N_MIN) {
            eps_xc[i] = 0.0;
            v_xc[i] = 0.0;
            continue;
        }
        const double rs = cbrt(3.0 / (4.0 * M_PI * rho[i]));
        double e, de;
        if (kind == XC_LDA_VWN) {
            double ec, dec;
            exchange(rs, &e, &de);
            vwn_correlation(rs, &ec, &dec);
            e += ec;
            de += dec;
        } else {
            gth_pade(rs, &e, &de);
        }
        eps_xc[i] = e;
        v_xc[i] = e - rs / 3.0 * de;
        /* Both exchange and correlation lower the energy of the uniform gas, and
         * so does the potential (v_x = (4/3) eps_x, v_c < 0 in both fits). */
        TD_ASSERT(isfinite(eps_xc[i]) && isfinite(v_xc[i]) && eps_xc[i] < 0.0 && v_xc[i] < 0.0,
                  "eps_xc and v_xc must be finite and negative for n > 0");
    }
}
