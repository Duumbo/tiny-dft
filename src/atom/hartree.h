/* hartree.h -- Hartree potential of a spherical electron density (milestone M2.2).
 *
 * For a spherical density n(r), the Hartree potential V_H(r) = int n(r')/|r - r'| d^3r'
 * is ([S35] eq. (6.32), Gauss theorem; [S34] eq. (58), L = 0 term):
 *
 *     V_H(r) = Q(r)/r + int_r^inf 4 pi r' n(r') dr',   Q(r) = int_0^r 4 pi r'^2 n(r') dr',
 *
 * the charge inside r seen as a point charge, plus the shells outside r.
 * Equivalently, U = r V_H solves the radial Poisson equation U'' = -4 pi r n(r),
 * with U(0) = 0 and U(r) -> Q (total charge) as r -> inf.
 * The method used is described in hartree.c.
 */
#ifndef TINYDFT_HARTREE_H
#define TINYDFT_HARTREE_H

#include "atom/radial_grid.h"

/* V_H(r) of the spherical density n(r) = rho->f (electrons per bohr^3, so that
 * int 4 pi r^2 n dr is the electron count), Hartree atomic units.
 * Preconditions (checked): rho and v_h allocated on the same grid, n finite and
 * >= 0, n decayed at r_max.
 * Postconditions (checked): V_H non-increasing (dV_H/dr = -Q(r)/r^2 <= 0) and
 * V_H(r_max) = Q/r_max. */
void radial_hartree(const radial_function *rho, radial_function *v_h);

#endif /* TINYDFT_HARTREE_H */
