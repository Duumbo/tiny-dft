# Sources

Every equation, constant or reference value in the code cites a source as `[Sxx]`, followed by the exact
location (equation, table, page), e.g. `/* PZ81 correlation, [S05] eq. (C3) */`. This file lists those IDs.

- A source enters this file in the same pull request that first cites it in the code.
- IDs are stable and never reused. Gaps in the numbering are sources that were consulted while designing the
  code but are not cited by it.
- Where only an arXiv version was read, the entry says so. The published version is the reference of record.

| ID | Reference | DOI / URL | Used in the code for |
|---|---|---|---|
| S02 | W. Kohn, L. J. Sham, "Self-Consistent Equations Including Exchange and Correlation Effects", Phys. Rev. 140, A1133 (1965) | [10.1103/PhysRev.140.A1133](https://doi.org/10.1103/PhysRev.140.A1133) | LDA potential, eq. (2.7); double-counting total energy, eq. (2.10) |
| S06 | S. Goedecker, M. Teter, J. Hutter, "Separable dual-space Gaussian pseudopotentials", Phys. Rev. B 54, 1703 (1996). Read in the arXiv version, mtrl-th/9512004 | [10.1103/PhysRevB.54.1703](https://doi.org/10.1103/PhysRevB.54.1703) | GTH Padé LDA functional (Appendix) |
| S08 | S. Kotochigova, Z. H. Levine, E. L. Shirley, M. D. Stiles, C. W. Clark, "Local-density-functional calculations of the energy of atoms", Phys. Rev. A 55, 191 (1997); erratum Phys. Rev. A 56, 5191 (1997); NIST Standard Reference Database 141, *Atomic Reference Data for Electronic Structure Calculations* | [10.1103/PhysRevA.55.191](https://doi.org/10.1103/PhysRevA.55.191); [10.18434/T4ZP4F](https://doi.org/10.18434/T4ZP4F) | VWN correlation (eq. 6 of the NIST pages); atomic reference energies |
| S27 | LAPACK Users' Guide, 3rd ed., and the LAPACKE C interface page | [netlib.org/lapack/lug](https://www.netlib.org/lapack/lug/); [netlib.org/lapack/lapacke.html](https://www.netlib.org/lapack/lapacke.html) | column-major layout; one-triangle storage of Hermitian/symmetric matrices |
