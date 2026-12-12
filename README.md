# tiny-dft

A minimal Kohn–Sham DFT code written from scratch in C, for learning. Every equation in the code cites its
source; the sources are listed in [`SOURCES.md`](SOURCES.md).

## Build and test

```sh
make          # library and apps
make test     # every test program in tests/
```

Requirements: gcc (C11), LAPACKE and BLAS (OpenBLAS), FFTW3, pkg-config.

## Layout

| Folder | Content |
|---|---|
| `src/common/` | shared code: constants, invariant checks (`check.h`), LDA |
| `src/atom/` | radial atom (milestone M2) |
| `src/pw/` | plane waves (milestones M3, M4) |
| `apps/` | one small program per milestone |
| `tests/` | one plain-C test program per module (`test_util.h` helpers) |
| `inputs/` | input files; each parameter file cites its source ID |
| `scripts/` | plotting and fitting, outside the solver; `run_meta.sh` |
| `runs/` | run outputs, not tracked by git; each has a `meta.txt` |

## Conventions

- Hartree atomic units inside the code.
- Every function implementing an equation cites `[Sxx] eq. (n)`, with `Sxx` listed in `SOURCES.md`.
- Invariants are checked in the code with `TD_ASSERT` / `TD_ASSERT_CLOSE` (always active, even with `NDEBUG`).
