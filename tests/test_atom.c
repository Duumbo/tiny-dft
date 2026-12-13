/* test_atom.c -- the SCF machinery of the spherical atom (M2.4).
 *
 * The physics validation against NIST (He, Be, Ne) is M2.5; these tests check the
 * pieces and their wiring:
 *   1. atom_density on hydrogen-like orbitals (Ne-like configuration, Z = 10):
 *      pointwise against sum occ u^2/(4 pi r^2) and the electron count.
 *   2. atom_potential on a known density: V_H against the closed form of
 *      tests/test_hartree.c, v_xc/eps_xc against xc_lda_eval, v_eff = -Z/r + v_h + v_xc.
 *   3. atom_scf_step: first step from rho = 0 (charge after mixing, drho), mix = 1
 *      (rho becomes the output density), decrease of drho over 40 steps.
 *   4. atom_scf on He: convergence; energy bookkeeping (total = sum of terms,
 *      band = sum occ eps); each energy term recomputed from the final state; direct
 *      vs double-counting form; a loose sanity check against NIST.
 *   5. Invalid configurations and arguments abort.
 * Run with -v to print the measured values and the SCF log.
 */
#define _XOPEN_SOURCE 700 /* fork, waitpid, M_PI */

#include <math.h>
#include <signal.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "atom/atom.h"
#include "atom/radial_grid.h"
#include "atom/radial_solver.h"
#include "common/xc_lda.h"
#include "test_util.h"

static int verbose = 0;

/* Grid from e^{-8}/Z (as the other radial tests) to 40 bohr, step close to h.
 * r_max is not scaled with 1/Z: a neutral atom's density decays with its
 * ionisation energy, not with Z (He, Ne: n ~ e^{-2 r} or slower than e^{-2.2 r}). */
static radial_grid *make_grid(double Z, double h)
{
    const double r_min = exp(-8.0) / Z, r_max = 40.0;
    size_t n = (size_t)(log(r_max / r_min) / h) + 1;
    return radial_grid_alloc_log(n, r_min, r_max);
}

/* Hydrogen-like orbitals u = r R, [S36] eq. 18.39.34 (normalisation checked below). */
static double u_1s(double r, const void *ctx)
{
    const double Z = *(const double *)ctx;
    return 2.0 * pow(Z, 1.5) * r * exp(-Z * r);
}

static double u_2s(double r, const void *ctx)
{
    const double Z = *(const double *)ctx;
    return 2.0 * pow(Z / 2.0, 1.5) * r * (1.0 - Z * r / 2.0) * exp(-Z * r / 2.0);
}

static double u_2p(double r, const void *ctx)
{
    const double Z = *(const double *)ctx;
    return 0.5 * sqrt(Z / 6.0) * Z * Z * r * r * exp(-Z * r / 2.0);
}

/* int 4 pi r^2 f(r) dr */
static double integrate_3d(const radial_function *f)
{
    const radial_grid *g = f->grid;
    radial_function w = radial_function_alloc(g);
    for (size_t i = 0; i < g->n; i++)
        w.f[i] = 4.0 * M_PI * g->r[i] * g->r[i] * f->f[i];
    const double s = radial_integrate(&w);
    radial_function_free(&w);
    return s;
}

/* int 4 pi r^2 f(r) g(r) dr */
static double integrate_3d_product(const radial_function *f, const radial_function *g2)
{
    const radial_grid *g = f->grid;
    radial_function w = radial_function_alloc(g);
    for (size_t i = 0; i < g->n; i++)
        w.f[i] = 4.0 * M_PI * g->r[i] * g->r[i] * f->f[i] * g2->f[i];
    const double s = radial_integrate(&w);
    radial_function_free(&w);
    return s;
}

static shell he_shells[] = {{2.0, 1, 0}};
static const atom_config he = {2.0, 1, he_shells};

static shell ne_shells[] = {{2.0, 1, 0}, {2.0, 2, 0}, {6.0, 2, 1}};
static const atom_config ne = {10.0, 3, ne_shells};

/* ---- 1. density ------------------------------------------------------------- */

static void test_density(void)
{
    double Z = ne.Z;
    radial_grid *g = make_grid(Z, 0.01);
    atom_state *st = atom_state_alloc(g, &ne, XC_LDA_VWN);

    /* The state copies the shells and sets the starting energies (atom.h). */
    for (size_t k = 0; k < ne.nshell; k++) {
        CHECK(st->orb[k].s.n == ne.shells[k].n && st->orb[k].s.l == ne.shells[k].l);
        CHECK(st->orb[k].s.occ == ne.shells[k].occ);
        const double n = st->orb[k].s.n;
        CHECK_CLOSE(st->orb[k].eps, -Z * Z / (2.0 * n * n), 1e-14 * Z * Z);
    }

    radial_function_fill(&st->orb[0].u, u_1s, &Z);
    radial_function_fill(&st->orb[1].u, u_2s, &Z);
    radial_function_fill(&st->orb[2].u, u_2p, &Z);

    /* The analytic orbitals are normalised: int u^2 dr = 1 up to the missing
     * [0, r_min], ~ (4/3) Z^3 r_min^3 = (4/3) e^{-24} = 5e-11 for 1s (see
     * test_radial_grid.c). 1e-9. */
    for (size_t k = 0; k < 3; k++) {
        radial_function u2 = radial_function_alloc(g);
        for (size_t i = 0; i < g->n; i++)
            u2.f[i] = st->orb[k].u.f[i] * st->orb[k].u.f[i];
        CHECK_CLOSE(radial_integrate(&u2), 1.0, 1e-9);
        radial_function_free(&u2);
    }

    radial_function n = radial_function_alloc(g);
    atom_density(st, &n);

    /* Pointwise: the same sum written here, so only rounding differs (1e-13 relative). */
    double worst = 0.0;
    for (size_t i = 0; i < g->n; i++) {
        const double r = g->r[i];
        const double a = u_1s(r, &Z), b = u_2s(r, &Z), c = u_2p(r, &Z);
        const double want = (2.0 * a * a + 2.0 * b * b + 6.0 * c * c) / (4.0 * M_PI * r * r);
        if (want > 0.0)
            worst = fmax(worst, fabs(n.f[i] - want) / want);
        CHECK(n.f[i] >= 0.0);
    }
    if (verbose)
        printf("  density (Ne-like, hydrogenic): max rel diff = %.2e, electrons = %.12f\n",
               worst, integrate_3d(&n));
    CHECK(worst < 1e-13);
    /* Electron count: 10 up to the missing [0, r_min] (5e-11 per 1s electron). 1e-9 relative. */
    CHECK_CLOSE(integrate_3d(&n) / 10.0, 1.0, 1e-9);

    radial_function_free(&n);
    atom_state_free(st);
    radial_grid_free(g);
}

/* ---- 2. potential ----------------------------------------------------------- */

static void test_potential(void)
{
    double Z = he.Z;
    radial_grid *g = make_grid(Z, 0.01);
    atom_state *st = atom_state_alloc(g, &he, XC_LDA_VWN);

    /* rho = two electrons in the hydrogen-like 1s: n = 2 (Z^3/pi) e^{-2Zr}. Its V_H is
     * twice the closed form of tests/test_hartree.c: 2 [1/r - (Z + 1/r) e^{-2Zr}]. */
    for (size_t i = 0; i < g->n; i++)
        st->rho.f[i] = 2.0 * Z * Z * Z / M_PI * exp(-2.0 * Z * g->r[i]);
    atom_potential(st);

    radial_function e_ref = radial_function_alloc(g), v_ref = radial_function_alloc(g);
    xc_lda_eval(XC_LDA_VWN, g->n, st->rho.f, e_ref.f, v_ref.f);

    double err_h = 0.0, err_xc = 0.0, err_eff = 0.0;
    for (size_t i = 0; i < g->n; i++) {
        const double r = g->r[i];
        const double vh = 2.0 * (-expm1(-2.0 * Z * r) / r - Z * exp(-2.0 * Z * r));
        err_h = fmax(err_h, fabs(st->v_h.f[i] - vh) / vh);
        err_xc = fmax(err_xc, fabs(st->v_xc.f[i] - v_ref.f[i]) + fabs(st->eps_xc.f[i] - e_ref.f[i]));
        const double veff = -Z / r + st->v_h.f[i] + st->v_xc.f[i];
        err_eff = fmax(err_eff, fabs(st->v_eff.f[i] - veff) / (Z / r));
    }
    if (verbose)
        printf("  potential: V_H max rel err = %.2e, xc diff = %.2e, v_eff rel diff = %.2e\n",
               err_h, err_xc, err_eff);
    /* V_H: test_hartree.c measures 3.5e-10 at h = 0.01 and allows 4e-9. */
    CHECK(err_h < 4e-9);
    /* xc: the same function on the same input, so the same numbers. */
    CHECK(err_xc == 0.0);
    /* v_eff: a sum of three terms, rounding only (relative to the largest, Z/r). */
    CHECK(err_eff < 1e-14);

    radial_function_free(&e_ref);
    radial_function_free(&v_ref);
    atom_state_free(st);
    radial_grid_free(g);
}

/* ---- 3. single steps -------------------------------------------------------- */

static void test_steps(void)
{
    radial_grid *g = make_grid(he.Z, 0.01);

    /* First step from rho = 0 (v_eff = -Z/r): every orbital is hydrogen-like, the
     * output density holds 2 electrons, so drho = int |n_out - 0| = 2, and after
     * mixing at 0.5 the input density holds 1 electron. 1e-9: the electron count
     * on the grid (see test_density). */
    atom_state *st = atom_state_alloc(g, &he, XC_LDA_VWN);
    atom_potential(st); /* rho = 0 after alloc */
    atom_scf_step(st, 0.5);
    if (verbose)
        printf("  step 1 from rho = 0: drho = %.12f, electrons after mixing = %.12f, eps_1s = %.10f\n",
               st->drho, integrate_3d(&st->rho), st->orb[0].eps);
    CHECK(st->iter == 1);
    CHECK_CLOSE(st->drho, 2.0, 2e-9);
    CHECK_CLOSE(integrate_3d(&st->rho), 1.0, 1e-9);
    /* The orbitals of step 1 were solved in -Z/r: eps_1s = -Z^2/2 = -2 to the
     * solver's accuracy at h = 0.01 (test_radial_solver.c: < 4.9e-9 relative). */
    CHECK_CLOSE(st->orb[0].eps / -2.0, 1.0, 1e-8);

    /* Further steps: drho must decrease. Linear mixing at 0.5 converges He
     * geometrically; after 40 steps drho is required to be 1e-3 of the first. */
    const double drho1 = st->drho;
    for (int k = 0; k < 39; k++) {
        atom_scf_step(st, 0.5);
        if (verbose)
            printf("  step %2d: drho = %.3e  |E - E_dc| = %.3e\n", st->iter, st->drho,
                   fabs(st->E.total - st->E.total_dc));
    }
    CHECK(st->iter == 40);
    CHECK(st->drho < 1e-3 * drho1);

    /* mix = 1: the new input density is the output density of the orbitals. Up to
     * rounding, since mixing may be written rho + mix (n_out - rho): 1e-14 of max n. */
    atom_scf_step(st, 1.0);
    radial_function n = radial_function_alloc(g);
    atom_density(st, &n);
    double worst = 0.0, nmax = 0.0;
    for (size_t i = 0; i < g->n; i++) {
        worst = fmax(worst, fabs(st->rho.f[i] - n.f[i]));
        nmax = fmax(nmax, n.f[i]);
    }
    CHECK(worst <= 1e-14 * nmax);

    radial_function_free(&n);
    atom_state_free(st);
    radial_grid_free(g);
}

/* ---- 4. full SCF on He ------------------------------------------------------- */

static void test_scf_he(void)
{
    const double Z = he.Z;
    radial_grid *g = make_grid(Z, 0.01);
    atom_state *st = atom_state_alloc(g, &he, XC_LDA_VWN);
    const scf_params p = {.mix = 0.5, .tol = 1e-10, .max_iter = 200};
    const int converged = atom_scf(st, &p, verbose ? stdout : NULL);

    CHECK(converged == 1);
    CHECK(st->drho < p.tol);
    CHECK(st->iter >= 2 && (size_t)st->iter <= p.max_iter);

    /* Bookkeeping: rounding only. */
    const atom_energies *E = &st->E;
    CHECK_CLOSE(E->total, E->kin + E->enuc + E->hartree + E->xc, 1e-13 * fabs(E->total));
    double band = 0.0;
    for (size_t k = 0; k < he.nshell; k++)
        band += st->orb[k].s.occ * st->orb[k].eps;
    CHECK_CLOSE(E->band, band, 1e-13 * fabs(band));

    /* The final orbital: bound, no node, density holds 2 electrons. */
    CHECK(st->orb[0].eps < 0.0);
    CHECK(radial_count_nodes(&st->orb[0].u) == 0);
    CHECK_CLOSE(integrate_3d(&st->rho), 2.0, 2e-9);

    /* Each energy term recomputed from the final state, [S02] eqs. (2.1)-(2.3).
     * The state holds the mixed input density, the library used the output density
     * for the direct form; at drho < 1e-10 they differ by ~1e-10 electrons, so
     * the terms agree to ~1e-9 Ha. Tolerance 1e-8 Ha. */
    radial_function minus_z_over_r = radial_function_alloc(g);
    for (size_t i = 0; i < g->n; i++)
        minus_z_over_r.f[i] = -Z / g->r[i];
    const double enuc = integrate_3d_product(&st->rho, &minus_z_over_r);
    const double eh = 0.5 * integrate_3d_product(&st->rho, &st->v_h);
    const double exc = integrate_3d_product(&st->rho, &st->eps_xc);
    const double kin = E->band - integrate_3d_product(&st->rho, &st->v_eff);
    if (verbose) {
        printf("  He: E = %.8f  E_dc = %.8f  |diff| = %.2e  iter = %d\n", E->total, E->total_dc,
               fabs(E->total - E->total_dc), st->iter);
        printf("  He: kin %.8f (%.8f)  enuc %.8f (%.8f)  hartree %.8f (%.8f)  xc %.8f (%.8f)\n",
               E->kin, kin, E->enuc, enuc, E->hartree, eh, E->xc, exc);
        printf("  He: eps_1s = %.8f\n", st->orb[0].eps);
    }
    CHECK_CLOSE(E->enuc, enuc, 1e-8);
    CHECK_CLOSE(E->hartree, eh, 1e-8);
    CHECK_CLOSE(E->xc, exc, 1e-8);
    /* kin = band - int v_eff n: T_s = sum occ (eps - int v_eff u^2 dr) [derived from
     * [S02] eq. (2.8)], with v_eff the potential of the last solve; the state's
     * v_eff was rebuilt after the last mixing, so again ~1e-9 Ha apart. */
    CHECK_CLOSE(E->kin, kin, 1e-8);

    /* Direct vs double-counting form ([S02] eq. (2.10)): equal at self-consistency.
     * Tolerance 1e-8 Ha: PROVISIONAL, to be set from the measured difference once
     * atom.c is written (then ~10 x the measurement, as for the other tests). */
    CHECK_CLOSE(E->total, E->total_dc, 1e-8);

    /* Sanity only (the validation is M2.5, with a stated tolerance): NIST LDA
     * He E_tot = -2.834836 Ha, eps_1s = -0.570425 Ha ([S08], theory.md §5.4).
     * 1e-3 Ha catches a missing factor or term, not a grid effect. */
    CHECK_CLOSE(E->total, -2.834836, 1e-3);
    CHECK_CLOSE(st->orb[0].eps, -0.570425, 1e-3);

    radial_function_free(&minus_z_over_r);
    atom_state_free(st);
    radial_grid_free(g);
}

/* ---- 5. invalid input -------------------------------------------------------- */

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

static void alloc_cfg(const atom_config *cfg)
{
    radial_grid *g = make_grid(cfg->Z, 0.05);
    atom_state_alloc(g, cfg, XC_LDA_VWN);
}

static void charged(void) /* He+ : sum occ != Z */
{
    shell s[] = {{1.0, 1, 0}};
    const atom_config c = {2.0, 1, s};
    alloc_cfg(&c);
}

static void overfilled(void) /* 1s^3 */
{
    shell s[] = {{3.0, 1, 0}};
    const atom_config c = {3.0, 1, s};
    alloc_cfg(&c);
}

static void l_too_large(void) /* "1p" */
{
    shell s[] = {{2.0, 1, 1}};
    const atom_config c = {2.0, 1, s};
    alloc_cfg(&c);
}

static void bad_mix(void)
{
    radial_grid *g = make_grid(he.Z, 0.05);
    atom_state *st = atom_state_alloc(g, &he, XC_LDA_VWN);
    atom_potential(st);
    atom_scf_step(st, 1.5);
}

static void density_other_grid(void)
{
    radial_grid *g = make_grid(he.Z, 0.05), *g2 = make_grid(he.Z, 0.05);
    atom_state *st = atom_state_alloc(g, &he, XC_LDA_VWN);
    radial_function n = radial_function_alloc(g2);
    atom_density(st, &n);
}

/* The abort tests would also pass if atom_state_alloc itself aborted (a stub, or
 * a bug), so first check that a valid configuration does not abort. */
static void valid_alloc(void)
{
    alloc_cfg(&ne);
}

int main(int argc, char **argv)
{
    verbose = (argc > 1 && strcmp(argv[1], "-v") == 0);
    CHECK(!aborts(valid_alloc));
    if (test_failures == 0) { /* the rest needs a working atom_state_alloc */
        test_density();
        test_potential();
        test_steps();
        test_scf_he();
        CHECK(aborts(charged));
        CHECK(aborts(overfilled));
        CHECK(aborts(l_too_large));
        CHECK(aborts(bad_mix));
        CHECK(aborts(density_other_grid));
    }
    return TEST_REPORT("test_atom");
}
