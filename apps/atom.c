/* atom.c -- self-consistent LDA calculation of a spherical atom (milestone M2.4).
 *
 * Usage: atom INPUT
 *
 * INPUT is a plain-text file, one keyword per line, '#' starts a comment:
 *
 *     Z      2                 nuclear charge (> 0)
 *     shell  1 0 2.0           n l occ; one line per shell, in the order of the
 *                              NIST tables (1s, 2s, 2p, ...); sum of occ = Z
 *     grid   8 40 0.01         x_min r_max h: logarithmic grid from r_min = e^{-x_min}/Z
 *                              to r_max (bohr), step h in ln r (radial_grid.h)
 *     xc     vwn               vwn | gth_pade (common/xc_lda.h)
 *     scf    0.5 1e-10 200     mixing fraction, tolerance on drho, maximum iterations
 *
 * Every keyword except shell appears exactly once; shell at least once.
 *
 * Output (stdout, plain text): the input echoed as comments, the SCF log of
 * atom_scf(), then the eigenvalues and the energy terms in Hartree. The energy
 * names follow the NIST tables [S08] (Etot, Ekin, Ecoul, Eenuc, Exc).
 * Exit status: 0 if converged, 1 on an input error, 2 if not converged.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "atom/atom.h"
#include "atom/radial_grid.h"
#include "common/xc_lda.h"

/* Everything read from the input file. Private to this app. */
typedef struct {
    double       Z;
    double       x_min, r_max, h; /* grid */
    shell       *shells;
    size_t       nshell;
    scf_params   scf;
    xc_kind      xc;
    unsigned char seen_Z, seen_grid, seen_xc, seen_scf; /* keyword counts (xc + these: 8 bytes, no padding) */
} input;

static void fail(const char *file, int line, const char *msg)
{
    fprintf(stderr, "%s:%d: %s\n", file, line, msg);
    exit(1);
}

/* Parse one line (comment already removed); blank lines are ignored. */
static void parse_line(input *in, char *text, const char *file, int line)
{
    char key[16], word[32], extra[2];
    if (sscanf(text, "%15s", key) != 1)
        return; /* blank */
    const char *args = strstr(text, key) + strlen(key);

    if (strcmp(key, "Z") == 0) {
        if (sscanf(args, "%lf %1s", &in->Z, extra) != 1 || !(in->Z > 0.0))
            fail(file, line, "expected: Z <charge > 0>");
        in->seen_Z++;
    } else if (strcmp(key, "shell") == 0) {
        shell s;
        if (sscanf(args, "%d %d %lf %1s", &s.n, &s.l, &s.occ, extra) != 3)
            fail(file, line, "expected: shell <n> <l> <occ>");
        shell *grown = realloc(in->shells, (in->nshell + 1) * sizeof *grown);
        if (grown == NULL)
            fail(file, line, "out of memory");
        in->shells = grown;
        in->shells[in->nshell++] = s; /* ranges are checked by atom_state_alloc */
    } else if (strcmp(key, "grid") == 0) {
        if (sscanf(args, "%lf %lf %lf %1s", &in->x_min, &in->r_max, &in->h, extra) != 3
            || !(in->r_max > 0.0) || !(in->h > 0.0))
            fail(file, line, "expected: grid <x_min> <r_max > 0> <h > 0>");
        in->seen_grid++;
    } else if (strcmp(key, "xc") == 0) {
        if (sscanf(args, "%31s %1s", word, extra) != 1)
            fail(file, line, "expected: xc vwn | gth_pade");
        if (strcmp(word, "vwn") == 0)
            in->xc = XC_LDA_VWN;
        else if (strcmp(word, "gth_pade") == 0)
            in->xc = XC_LDA_GTH_PADE;
        else
            fail(file, line, "unknown xc (vwn | gth_pade)");
        in->seen_xc++;
    } else if (strcmp(key, "scf") == 0) {
        long max_iter;
        if (sscanf(args, "%lf %lf %ld %1s", &in->scf.mix, &in->scf.tol, &max_iter, extra) != 3
            || !(in->scf.mix > 0.0 && in->scf.mix <= 1.0) || !(in->scf.tol > 0.0) || max_iter < 1)
            fail(file, line, "expected: scf <0 < mix <= 1> <tol > 0> <max_iter >= 1>");
        in->scf.max_iter = (size_t)max_iter;
        in->seen_scf++;
    } else {
        fail(file, line, "unknown keyword (Z, shell, grid, xc, scf)");
    }
}

static input read_input(const char *file)
{
    FILE *f = fopen(file, "r");
    if (f == NULL) {
        perror(file);
        exit(1);
    }
    input in = {0};
    char buf[256];
    int line = 0;
    while (fgets(buf, sizeof buf, f) != NULL) {
        line++;
        if (strchr(buf, '\n') == NULL && !feof(f))
            fail(file, line, "line too long (255 characters max)");
        char *hash = strchr(buf, '#');
        if (hash != NULL)
            *hash = '\0';
        parse_line(&in, buf, file, line);
    }
    fclose(f);
    if (in.seen_Z != 1 || in.seen_grid != 1 || in.seen_xc != 1 || in.seen_scf != 1)
        fail(file, line, "each of Z, grid, xc, scf must appear exactly once");
    if (in.nshell == 0)
        fail(file, line, "at least one shell line is needed");
    return in;
}

static char l_letter(int l)
{
    return l < 7 ? "spdfghi"[l] : '?';
}

int main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "usage: %s INPUT\n", argv[0]);
        return 1;
    }
    input in = read_input(argv[1]);

    const double r_min = exp(-in.x_min) / in.Z;
    if (!(r_min < in.r_max)) {
        fprintf(stderr, "%s: grid: r_min = e^{-x_min}/Z must be below r_max\n", argv[1]);
        return 1;
    }
    const size_t npts = (size_t)(log(in.r_max / r_min) / in.h) + 1;
    radial_grid *g = radial_grid_alloc_log(npts, r_min, in.r_max);
    const atom_config cfg = {in.Z, in.nshell, in.shells};

    printf("# tiny-dft atom: %s\n", argv[1]);
    printf("# Z = %g, configuration:", in.Z);
    for (size_t k = 0; k < in.nshell; k++)
        printf(" %d%c^%g", in.shells[k].n, l_letter(in.shells[k].l), in.shells[k].occ);
    printf("\n# grid: N = %zu, r_min = %.6e, r_max = %g, h = %.6f\n", g->n, r_min, in.r_max,
           radial_grid_step(g));
    printf("# xc = %s; scf: mix = %g, tol = %g, max_iter = %zu\n",
           in.xc == XC_LDA_VWN ? "vwn" : "gth_pade", in.scf.mix, in.scf.tol, in.scf.max_iter);

    atom_state *st = atom_state_alloc(g, &cfg, in.xc);
    const int converged = atom_scf(st, &in.scf, stdout);
    printf("# %s after %d iterations, drho = %.3e\n", converged ? "converged" : "NOT CONVERGED",
           st->iter, st->drho);

    printf("\n# eigenvalues (Ha)\n");
    for (size_t k = 0; k < in.nshell; k++)
        printf("%d%c  %18.10f\n", st->orb[k].s.n, l_letter(st->orb[k].s.l), st->orb[k].eps);

    const atom_energies *E = &st->E;
    printf("\n# energies (Ha)\n");
    printf("Etot     %18.10f\n", E->total);
    printf("Ekin     %18.10f\n", E->kin);
    printf("Ecoul    %18.10f\n", E->hartree);
    printf("Eenuc    %18.10f\n", E->enuc);
    printf("Exc      %18.10f\n", E->xc);
    printf("Etot_dc  %18.10f\n", E->total_dc);
    printf("Eband    %18.10f\n", E->band);

    atom_state_free(st);
    radial_grid_free(g);
    free(in.shells);
    return converged ? 0 : 2;
}
