# LOBPCG for MATLAB and GNU Octave

Native MATLAB and GNU Octave implementation of the Locally Optimal Block Preconditioned Conjugate Gradient (**LOBPCG**) method for computing extreme eigenpairs of real symmetric or complex Hermitian generalized eigenproblems $Ax = \lambda Bx$ with optional preconditioning and linear subspace constraints.

Tested in **MATLAB R2026b** (including Parallel Computing Toolbox `codistributed` arrays) and **GNU Octave 10.2.0**.

## Directory Structure

```text
lobpcg/
├── lobpcg.m              Main LOBPCG solver (Rev. 4.19)
├── lobpcg_Rev_4_13.m     Archived historical reference revision
├── lobpcg_examples.m     Runnable examples documented in lobpcg.m
├── README.md             This overview
├── tests/                Unit and input-format consistency test suites
│   ├── README.md
│   ├── test_lobpcg.m
│   └── test_lobpcg_input_formats.m
└── benchmarks/           Performance, accuracy, and cross-solver benchmarks + JSON baselines/diffs
    ├── README.md
    ├── benchmark_lobpcg_3d.m
    ├── benchmark_lobpcg_attainable_accuracy.m
    ├── benchmark_lobpcg_constraints.m
    ├── benchmark_lobpcg_solvers.m
    └── benchmark_lobpcg_*_reference*.json
```

### Solver & Examples
- [`lobpcg.m`](lobpcg.m): Main LOBPCG solver (Rev. 4.19). Supports full/sparse matrices, function handles, character-name functions, `single`/`double` real and complex arithmetic, mixed-precision operators/preconditioners, invariant and non-invariant linear constraints (standard and generalized, unpreconditioned and preconditioned), and MATLAB `codistributed` inputs.
- [`lobpcg_Rev_4_13.m`](lobpcg_Rev_4_13.m): Archived historical reference revision.
- [`lobpcg_examples.m`](lobpcg_examples.m): Runnable walkthrough of the examples documented in `lobpcg.m` (unpreconditioned, sequential constrained blocks with convergence-flag checks, modified incomplete-Cholesky preconditioning, generalized $B=I$, diagonal/nonsymmetric/nonlinear/selective preconditioners, `codistributed`, single precision, and clustered spectra).

### Unit Tests (`tests/`)
See [`tests/README.md`](tests/README.md) for full details and command examples:
- [`tests/test_lobpcg.m`](tests/test_lobpcg.m): Core unit-test suite (**62 tests** in MATLAB and GNU Octave).
- [`tests/test_lobpcg_input_formats.m`](tests/test_lobpcg_input_formats.m): Numerical consistency suite across input formats, mixed precisions, non-invariant generalized constraints, and `codistributed` arrays (**36 passed** in MATLAB; **30 passed, 6 skipped** in GNU Octave).

### Benchmarks (`benchmarks/`)
See [`benchmarks/README.md`](benchmarks/README.md) for full details, JSON artifact conventions, and command examples:
- [`benchmarks/benchmark_lobpcg_3d.m`](benchmarks/benchmark_lobpcg_3d.m): 3-D Dirichlet Laplacian unpreconditioned vs. modified incomplete-Cholesky (`ichol`) speedup benchmark with accuracy gating.
- [`benchmarks/benchmark_lobpcg_attainable_accuracy.m`](benchmarks/benchmark_lobpcg_attainable_accuracy.m): Attainable accuracy near `double` and `single` precision limits (`tolerance = 0`).
- [`benchmarks/benchmark_lobpcg_constraints.m`](benchmarks/benchmark_lobpcg_constraints.m): Non-invariant linear constraints benchmark across 2-D/3-D Laplacians, 2-D generalized FEM with non-diagonal consistent mass matrices, and generalized `MikotaPair` with `single`-precision preconditioning.
- [`benchmarks/benchmark_lobpcg_solvers.m`](benchmarks/benchmark_lobpcg_solvers.m): Accuracy-gated head-to-head comparison of `lobpcg` (sparse and matrix-free) against `eigs` and dense `eig` on `MikotaPair`, direct `Sakurai`, and inverse `Sakurai`.

## Quick Start

### Run All Unit Tests

**MATLAB:**
```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'C:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg\tests' `
  -batch 'test_lobpcg; test_lobpcg_input_formats'
```

**GNU Octave:**
```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'C:/Users/uurun/Documents/GitHub/blopex/blopex_tools/matlab/lobpcg/tests' `
  --eval 'test_lobpcg; test_lobpcg_input_formats'
```

### Run Solver Benchmark

**MATLAB:**
```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'C:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg\benchmarks' `
  -batch 'benchmark_lobpcg_solvers'
```

**GNU Octave:**
```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'C:/Users/uurun/Documents/GitHub/blopex/blopex_tools/matlab/lobpcg/benchmarks' `
  --eval 'benchmark_lobpcg_solvers'
```

## Reference
- A. V. Knyazev, *Toward the Optimal Preconditioned Eigensolver: Locally Optimal Block Preconditioned Conjugate Gradient Method*, SIAM Journal on Scientific Computing 23(2): 517–541 (2001). DOI: [10.1137/S1064827500366124](https://doi.org/10.1137/S1064827500366124)
