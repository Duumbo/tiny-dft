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
| S27 | LAPACK Users' Guide, 3rd ed.; the LAPACKE C interface page; the documentation headers of DSYEV and DSTEVR in the Reference-LAPACK sources | [netlib.org/lapack/lug](https://www.netlib.org/lapack/lug/); [netlib.org/lapack/lapacke.html](https://www.netlib.org/lapack/lapacke.html); [github.com/Reference-LAPACK/lapack](https://github.com/Reference-LAPACK/lapack) (`SRC/dsyev.f`, `SRC/dstevr.f`) | column-major layout; one-triangle storage of Hermitian/symmetric matrices; dense and tridiagonal eigensolvers, ABSTOL for relative accuracy |
| S34 | N. A. W. Holzwarth, "Notes for revised form of atompaw code", Wake Forest University (December 28, 2010) | [pwpaw.wfu.edu](http://pwpaw.wfu.edu) | radial functions φ_nl(r)/r · Y_lm, eq. (1); radial kinetic operator, eq. (76); Hartree potential of a spherical density, eq. (58), L = 0 term |
| S35 | P. Giannozzi, *Numerical Methods in Quantum Mechanics*, lecture notes, Universities of Udine and Trieste (version of May 27, 2021), Ch. 1.3, Ch. 2, Sec. 6.2 and App. D.1 | [fisica.uniud.it/~giannozz/Corsi/MQ/mq.html](https://www.fisica.uniud.it/~giannozz/Corsi/MQ/mq.html) | logarithmic grid and integration rule, eqs. (2.32)–(2.39); Numerov method, eqs. (1.30)–(1.33); shooting, node counting and energy correction, Sec. 1.3.2, 2.3.2, eqs. (2.37)–(2.40); boundary behaviour, eq. (2.21); 3-point second derivative, eqs. (1.27)–(1.28), and the tridiagonal matrix form, Appendix A, eqs. (A.1)–(A.5); Numerov with a source term and Poisson's equation, eqs. (1.22)–(1.23); Hartree potential by the Gauss theorem, eq. (6.32); 1s–1s Coulomb integral 5Z/4 Ry, eqs. (D.4), (D.7)–(D.9), and Ha = 2 Ry, eq. (2.20) (tests) |
| S36 | NIST Digital Library of Mathematical Functions, §18.39(ii), "A 3D Separable Quantum System, the Hydrogen Atom" | [dlmf.nist.gov/18.39](https://dlmf.nist.gov/18.39) | hydrogen-like eigenvalues, eq. 18.39.35; radial functions, eq. 18.39.34 (tests only) |
| S37 | NIST Digital Library of Mathematical Functions, §3.5(i), "Trapezoidal Rules" (composite Simpson rule) | [dlmf.nist.gov/3.5](https://dlmf.nist.gov/3.5) | running integral on the radial grid: composite Simpson rule, eq. 3.5.7, and its error term, eq. 3.5.8 |
