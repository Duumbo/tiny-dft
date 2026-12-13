/* atom.c -- self-consistent Kohn-Sham LDA for the spherical atom (milestone M2.4).
 *
 * SKELETON: the function bodies are to be written by the user (M2.4 split of work:
 * the user writes the SCF logic, Claude the skeleton and tests/test_atom.c). Each
 * stub aborts with "not implemented" so that a missing piece cannot pass silently.
 *
 * Sources for the steps (see the M2.4 design):
 *   density        n = sum occ u^2 / (4 pi r^2): [S02] eq. (2.9), occupations [S30]
 *                  eq. (72), u = r R [S35] eq. (2.11); one radial function per shell
 *                  because sum_m |Y_lm|^2 = (2l+1)/(4 pi) ([S38] eq. 14.30.9 with
 *                  P_l(1) = 1, Table 18.6.1) [derived].
 *   kinetic        T_s = sum occ (eps - int v_eff u^2 dr) [derived from [S02] eq. (2.8)],
 *                  with v_eff the potential the orbitals were solved in.
 *   energies       E_enuc = -Z int n/r d^3r, E_H = 1/2 int n v_H d^3r,
 *                  E_xc = int n eps_xc d^3r: [S02] eqs. (2.1)-(2.3).
 *   double count.  E_dc = sum occ eps - E_H + int n (eps_xc - v_xc) d^3r: [S02] eq. (2.10),
 *                  evaluated with the input density.
 *   start          V_H = 0 (rho = 0, v_eff = -Z/r): [S35] sec. 6.2.
 *   mixing         rho <- mix n_out + (1 - mix) rho: [S35] eq. (6.33) applied to n
 *                  (V_H is linear in n, so this mixes V_H identically) [derived].
 *
 * Library functions available: radial_function_alloc/free/fill, radial_integrate,
 * radial_function_check(_same_grid) (radial_grid.h); radial_solve,
 * radial_count_nodes (radial_solver.h); radial_hartree (hartree.h); xc_lda_eval
 * (common/xc_lda.h); TD_ASSERT (common/check.h).
 */
#include "atom/atom.h"

#include "common/check.h"

atom_state *atom_state_alloc(const radial_grid *grid, const atom_config *cfg, xc_kind xc)
{
    (void)grid;
    (void)cfg;
    (void)xc;
    /* TODO(user): check the configuration (atom.h), allocate the state, its orbitals
     * and radial functions, set orb[k].s and orb[k].eps. */
    TD_ASSERT(0, "atom_state_alloc: not implemented (M2.4)");
    return NULL;
}

void atom_state_free(atom_state *st)
{
    (void)st;
    /* TODO(user): free everything atom_state_alloc allocated (not grid, not cfg);
     * accept NULL. */
    TD_ASSERT(0, "atom_state_free: not implemented (M2.4)");
}

void atom_density(const atom_state *st, radial_function *n)
{
    (void)st;
    (void)n;
    /* TODO(user): n(r) = sum occ u^2 / (4 pi r^2); check n >= 0 and the electron count. */
    TD_ASSERT(0, "atom_density: not implemented (M2.4)");
}

void atom_potential(atom_state *st)
{
    (void)st;
    /* TODO(user): v_h, eps_xc, v_xc from st->rho; v_eff = -Z/r + v_h + v_xc. */
    TD_ASSERT(0, "atom_potential: not implemented (M2.4)");
}

void atom_scf_step(atom_state *st, double mix)
{
    (void)st;
    (void)mix;
    /* TODO(user): steps 1-6 of atom.h. */
    TD_ASSERT(0, "atom_scf_step: not implemented (M2.4)");
}

int atom_scf(atom_state *st, const scf_params *p, FILE *log)
{
    (void)st;
    (void)p;
    (void)log;
    /* TODO(user): start from rho = 0 (atom_potential), loop atom_scf_step until
     * drho < tol or max_iter; at convergence check E.total ~ E.total_dc. */
    TD_ASSERT(0, "atom_scf: not implemented (M2.4)");
    return 0;
}
