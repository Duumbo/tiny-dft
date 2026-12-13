/* xc_lda.h -- LDA exchange-correlation, spin-unpolarised, Hartree units.
 *
 * Two parametrisations of the same Ceperley-Alder electron-gas data:
 *   XC_LDA_VWN       Vosko-Wilk-Nusair correlation ([S08] NIST eq. 6, paramagnetic
 *                    parameters) + exact exchange; used by the NIST atomic
 *                    reference data, so the atom code is validated with it.
 *   XC_LDA_GTH_PADE  Goedecker-Teter-Hutter Pade fit of exchange + correlation
 *                    ([S06] Appendix); used to build the HGH pseudopotentials,
 *                    so the crystal code uses it.
 *
 * The implementations are file-local (static) functions in xc_lda.c, one per
 * kind, dispatched by xc_lda_eval().
 */
#ifndef TINYDFT_XC_LDA_H
#define TINYDFT_XC_LDA_H

#include <stddef.h>

typedef enum { XC_LDA_VWN, XC_LDA_GTH_PADE } xc_kind;

/* Pointwise: eps_xc[i] = energy per electron, v_xc[i] = d(n eps_xc)/dn
 * ([S02] eq. (2.7)), at density rho[i] >= 0, for i < n. Below 1e-30 bohr^-3
 * both are set to 0 (rounding limit of the fits, see xc_lda.c).
 * The caller provides the output arrays. */
void xc_lda_eval(xc_kind kind, size_t n, const double *rho,
                 double *eps_xc, double *v_xc);

#endif /* TINYDFT_XC_LDA_H */
