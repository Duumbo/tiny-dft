/* atom.h -- configuration, orbitals and SCF state of a spherical atom (milestone M2).
 *
 * Ownership: atom_state BORROWS its grid and configuration (const pointers);
 * the caller creates them before atom_state_alloc() and frees them after
 * atom_state_free(). atom_state owns everything else.
 *
 * Struct members are ordered by decreasing alignment so that there is no
 * padding; the build uses -Werror=padded to keep it that way.
 */
#ifndef TINYDFT_ATOM_H
#define TINYDFT_ATOM_H

#include <stddef.h>

#include "atom/radial_grid.h"
#include "common/xc_lda.h"

/* One shell n,l with its occupation, e.g. {6.0, 2, 1} = 2p^6.
 * Invariants: n >= 1, 0 <= l < n, 0 <= occ <= 2(2l+1). */
typedef struct {
    double occ;
    int    n, l;
} shell;

typedef struct {
    double Z;        /* nuclear charge */
    size_t nshell;
    shell *shells;   /* nshell shells, in the order of the reference tables: 1s, 2s, 2p, ... */
} atom_config;

/* One radial orbital per shell. Filled by radial_solve(): s is input,
 * eps is the starting guess on input and the eigenvalue on output. */
typedef struct {
    shell           s;    /* quantum numbers and occupation (copy) */
    double          eps;  /* Kohn-Sham eigenvalue */
    radial_function u;    /* u(r) = r R(r) on the grid */
} radial_orbital;

/* Energy terms. The first four are the columns of the NIST LDA tables
 * (Ekin, Eenuc, Ecoul, Exc) [S08]. */
typedef struct {
    double kin;
    double enuc;
    double hartree;
    double xc;
    double total;     /* kin + enuc + hartree + xc                        */
    double band;      /* sum over orbitals of occ * eps                   */
    double total_dc;  /* double-counting form, [S02] eq. (2.10)            */
} atom_energies;

typedef struct {
    const radial_grid *grid;   /* borrowed */
    const atom_config *cfg;    /* borrowed */

    radial_orbital *orb;       /* cfg->nshell orbitals */
    radial_function rho;       /* electron density n(r) */
    radial_function v_h;       /* Hartree potential */
    radial_function v_xc;      /* exchange-correlation potential */
    radial_function eps_xc;    /* exchange-correlation energy per electron */
    radial_function v_eff;     /* -Z/r + v_h + v_xc */

    atom_energies E;
    double  drho;              /* density change in the last SCF iteration */
    int     iter;              /* SCF iterations done */
    xc_kind xc;
} atom_state;

/* SCF settings, chosen by the application, never by the library. */
typedef struct {
    double mix;       /* linear mixing fraction, 0 < mix <= 1 */
    double tol;       /* convergence threshold on drho        */
    size_t max_iter;
} scf_params;

atom_state *atom_state_alloc(const radial_grid *grid, const atom_config *cfg, xc_kind xc);
void        atom_state_free(atom_state *st);

#endif /* TINYDFT_ATOM_H */
