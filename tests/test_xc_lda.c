/* test_xc_lda.c -- LDA exchange-correlation, VWN and GTH Pade (M2.3).
 *
 * 1. Exchange constant: r_s eps_xc -> -(3/4)(9/(4 pi^2))^{1/3} as r_s -> 0
 *    ([S02] eq. (2.19), energy derived in xc_lda.c).
 * 2. Both functionals against the quantum Monte Carlo "best" eps_xc of [S06] Table 7.
 * 3. VWN high-density slope d eps_c / d ln r_s -> A = 0.0311 ([S05] eq. (C7)).
 * 4. VWN vs PZ81 within 0.0013 Ha ([S05] p. 5077).
 * 5. v_xc = d(n eps_xc)/dn against a finite difference.
 * 6. n = 0 and invalid densities.
 * Run with -v to print the measured values.
 */
#define _XOPEN_SOURCE 700 /* fork, waitpid, M_PI */

#include <math.h>
#include <signal.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "common/xc_lda.h"
#include "test_util.h"

static int verbose = 0;

static double density(double rs)
{
    return 3.0 / (4.0 * M_PI * rs * rs * rs); /* [S05] eq. (C1) */
}

static void eval1(xc_kind kind, double rs, double *eps, double *v)
{
    const double n = density(rs);
    xc_lda_eval(kind, 1, &n, eps, v);
}

static double eps_of(xc_kind kind, double rs)
{
    double e, v;
    eval1(kind, rs, &e, &v);
    return e;
}

/* Exchange energy per electron, [S02] eq. (2.19) with eps_x = (3/4) mu_x. */
static double eps_x(double rs)
{
    return -0.75 * cbrt(9.0 / (4.0 * M_PI * M_PI)) / rs;
}

/* PZ81 correlation, unpolarised, Hartree: [S05] eqs. (C3) (r_s >= 1) and (C5)
 * (r_s < 1), "Ceperley-Alder" column of Table XII, A and B from eq. (C7).
 * Used only as a reference in this test, not in the library. */
static double pz81_eps_c(double rs)
{
    if (rs >= 1.0)
        return -0.1423 / (1.0 + 1.0529 * sqrt(rs) + 0.3334 * rs);
    return 0.0311 * log(rs) - 0.048 + 0.0020 * rs * log(rs) - 0.0116 * rs;
}

/* [S06] Table 7: r_s and the "best" eps_xc (Ha), as printed (2 significant digits). */
static const double table7[][2] = {
    {0.01, -.46E+02}, {0.10, -.47E+01}, {0.50, -.99E+00}, {1.00, -.52E+00},
    {2.00, -.27E+00}, {3.00, -.19E+00}, {4.00, -.15E+00}, {5.00, -.12E+00},
    {6.00, -.10E+00}, {10.00, -.65E-01}, {20.00, -.34E-01}, {50.00, -.15E-01},
    {100.00, -.79E-02},
};
enum { NTABLE = sizeof table7 / sizeof table7[0] };

static const char *name(xc_kind k)
{
    return k == XC_LDA_VWN ? "VWN" : "GTH Pade";
}

static void test_exchange_limit(xc_kind kind)
{
    /* At r_s = 1e-10, r_s eps_c ~ 1e-10 * A ln r_s ~ 1e-10 (and similar for the
     * Pade fit, whose next term is (a1 - a0 b2) r_s / b1), so r_s eps_xc equals
     * the exchange constant to ~1e-9. Tolerance 1e-8 relative. */
    const double rs = 1e-10;
    const double got = rs * eps_of(kind, rs), want = rs * eps_x(rs);
    if (verbose)
        printf("  %-8s r_s eps_xc at r_s = 1e-10: %.15f (exchange %.15f)\n", name(kind), got, want);
    CHECK_CLOSE(got / want, 1.0, 1e-8);
}

static void test_table7(xc_kind kind)
{
    for (int k = 0; k < NTABLE; k++) {
        const double rs = table7[k][0], best = table7[k][1];
        const double e = eps_of(kind, rs);
        /* Tolerance: half a unit of the second printed digit of "best" (the
         * rounding of the table), plus 2 mHa for the fits themselves: the table
         * gives |Pade - best| and |PZ - best| <= 0.8 mHa for r_s >= 0.1, and VWN
         * is within 1.3 mHa of PZ [S05] p. 5077. At r_s = 0.01 the table gives
         * Pade - best = -0.04 Ha, which is below the rounding there (0.5 Ha). */
        const double half_unit = 0.5 * pow(10.0, floor(log10(fabs(best))) - 1.0);
        if (verbose)
            printf("  %-8s r_s = %6.2f  eps_xc = %13.6e  best = %9.2e  diff = %+.2e  tol = %.1e\n",
                   name(kind), rs, e, best, e - best, half_unit + 2e-3);
        CHECK_CLOSE(e, best, half_unit + 2e-3);
    }
}

static void test_vwn_slope(void)
{
    /* eps_c = eps_xc - eps_x; the slope between r_s = 1e-6 and 1e-8. Corrections
     * to A ln r_s are O(r_s^{1/2}) ~ 1e-3..1e-4 relative here, and the
     * cancellation eps_xc - eps_x loses ~1e-16 * 5e7 ~ 5e-9 Ha. [S05] prints
     * A = 0.0311, so the tolerance is 5e-5 (half its last digit). */
    const double r1 = 1e-6, r2 = 1e-8;
    const double ec1 = eps_of(XC_LDA_VWN, r1) - eps_x(r1);
    const double ec2 = eps_of(XC_LDA_VWN, r2) - eps_x(r2);
    const double slope = (ec1 - ec2) / (log(r1) - log(r2));
    if (verbose)
        printf("  VWN      d eps_c / d ln r_s at small r_s = %.7f (PZ81 (C7): 0.0311)\n", slope);
    CHECK_CLOSE(slope, 0.0311, 5e-5);
}

static void test_vwn_vs_pz81(void)
{
    double worst = 0.0;
    for (int k = 0; k < NTABLE; k++) {
        const double rs = table7[k][0];
        const double d = eps_of(XC_LDA_VWN, rs) - eps_x(rs) - pz81_eps_c(rs);
        if (verbose)
            printf("  VWN - PZ81 eps_c at r_s = %6.2f: %+.3e Ha\n", rs, d);
        worst = fmax(worst, fabs(d));
        /* [S05] p. 5077: VWN and PZ81 "never deviate ... by more than 0.0013 a.u.
         * absolutely". */
        CHECK(fabs(d) <= 1.3e-3);
    }
    if (verbose)
        printf("  VWN - PZ81: max |diff| = %.3e Ha\n", worst);
}

static void test_potential(xc_kind kind)
{
    /* Central difference of n eps_xc in n, relative step 1e-4: truncation
     * ~(1e-4)^2 = 1e-8 relative, rounding ~1e-16/1e-4 = 1e-12. Tolerance 1e-7
     * relative. r_s = 1 is included: VWN and Pade are smooth there (PZ81 would
     * not be, [S06] Appendix). */
    const double rs_list[] = {0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 20.0, 100.0};
    double worst = 0.0;
    for (size_t k = 0; k < sizeof rs_list / sizeof rs_list[0]; k++) {
        const double n = density(rs_list[k]), dn = 1e-4 * n;
        const double ns[3] = {n - dn, n, n + dn};
        double e[3], v[3];
        xc_lda_eval(kind, 3, ns, e, v);
        const double fd = (ns[2] * e[2] - ns[0] * e[0]) / (2.0 * dn);
        const double rel = fabs(v[1] - fd) / fabs(fd);
        worst = fmax(worst, rel);
        CHECK(rel < 1e-7);
    }
    if (verbose)
        printf("  %-8s v_xc vs finite difference of n eps_xc: max rel diff = %.2e\n",
               name(kind), worst);
}

static void test_zero_density(xc_kind kind)
{
    /* Below 1e-30: exactly 0 (xc_lda.c). Just above: negative, and VWN still
     * within 1e-8 of the exchange + correlation value (r_s ~ 3e9, where the
     * measured rounding error of eps_c is < 1e-8 relative). */
    const double n[4] = {0.0, 1e-300, 0.99e-30, 1e-27};
    double e[4], v[4];
    xc_lda_eval(kind, 4, n, e, v);
    for (int k = 0; k < 3; k++)
        CHECK(e[k] == 0.0 && v[k] == 0.0);
    CHECK(e[3] < 0.0 && v[3] < 0.0);
}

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

static void negative_density(void)
{
    const double n = -1e-6;
    double e, v;
    xc_lda_eval(XC_LDA_VWN, 1, &n, &e, &v);
}

static void nan_density(void)
{
    const double n = NAN;
    double e, v;
    xc_lda_eval(XC_LDA_GTH_PADE, 1, &n, &e, &v);
}

int main(int argc, char **argv)
{
    verbose = (argc > 1 && strcmp(argv[1], "-v") == 0);
    const xc_kind kinds[2] = {XC_LDA_VWN, XC_LDA_GTH_PADE};
    for (int k = 0; k < 2; k++) {
        test_exchange_limit(kinds[k]);
        test_table7(kinds[k]);
        test_potential(kinds[k]);
        test_zero_density(kinds[k]);
    }
    test_vwn_slope();
    test_vwn_vs_pz81();
    CHECK(aborts(negative_density));
    CHECK(aborts(nan_density));
    return TEST_REPORT("test_xc_lda");
}
