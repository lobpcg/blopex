# LOBPCG for MATLAB and GNU Octave

Native MATLAB and GNU Octave implementation of the Locally Optimal Block Preconditioned Conjugate Gradient (**LOBPCG**) method for computing extreme eigenpairs of real symmetric or complex Hermitian generalized eigenproblems $Ax = \lambda Bx$ with optional preconditioning and linear subspace constraints.

Tested in **MATLAB R2026b** (including Parallel Computing Toolbox `codistributed` arrays) and **GNU Octave 10.2.0**.

## Files

### Solver & Examples
- [`lobpcg.m`](lobpcg.m): Main LOBPCG solver (Rev. 4.19). Supports full/sparse matrices, function handles, character-name functions, `single`/`double` real and complex arithmetic, mixed-precision operators/preconditioners, linear constraints, and MATLAB `codistributed` inputs.
- [`lobpcg_Rev_4_13.m`](lobpcg_Rev_4_13.m): Archived historical reference revision.
- [`lobpcg_examples.m`](lobpcg_examples.m): Runnable walkthrough of the examples documented in `lobpcg.m` (unpreconditioned, sequential constrained blocks with convergence-flag checks, modified incomplete-Cholesky preconditioning, generalized $B=I$, diagonal/nonsymmetric/nonlinear/selective preconditioners, `codistributed`, single precision, and clustered spectra).

### Unit Tests
- [`test_lobpcg.m`](test_lobpcg.m): Core unit-test suite (**54 tests** in MATLAB and GNU Octave) covering input validation, warnings, operator/preconditioner/constraint forms (including non-invariant standard and generalized constraints), residual and history-endpoint checks, `ElasticRod` non-diagonal generalized FEM, 1-D Neumann Laplacian / Fiedler vector and largest eigenpairs via `-A`, complex Hermitian and `single` complex generalized problems, negative `single`-precision spectra, mixed `double`/`single` operators and preconditioners, `MikotaPair`, direct and inverse `Sakurai`, low-rank PSD and nonsymmetric graceful exits, exact `maxIterations` history lengths, and badly scaled initial vectors.
- [`test_lobpcg_input_formats.m`](test_lobpcg_input_formats.m): Numerical consistency suite across input representations and precisions (**31 passed** in MATLAB including `codistributed`; **25 passed, 6 skipped** in GNU Octave for unsupported sparse `single` and `codistributed` cases), including mixed sparse/function-handle/character-name operators, mixed `double`/`single` inputs, complex $A$ with real $B$, and `single` complex inputs.

### Benchmarks
All benchmarks use a deterministic IEEE-754 integer-exact initial-vector generator producing bit-identical starting vectors across MATLAB and GNU Octave, reject identical reference/diff JSON paths, match reference entries on full configuration metadata, and write runtime-specific JSON baselines and diffs (`*_reference_matlab.json` / `*_reference_octave.json` and `*_diff.json`):

- [`benchmark_lobpcg_3d.m`](benchmark_lobpcg_3d.m): Compares unpreconditioned vs. modified incomplete-Cholesky (`ichol`) preconditioned LOBPCG on 3-D Dirichlet Laplacians (`[49 50 51]` and `[50 50 50]`, block sizes 4 and 19) using [`../laplacian/laplacian_nd.m`](../laplacian/laplacian_nd.m), with accuracy-gated speedup reporting (`accuracyPassed` / `speedupValid`).
- [`benchmark_lobpcg_attainable_accuracy.m`](benchmark_lobpcg_attainable_accuracy.m): Measures attainable eigenvalue, eigenvector-subspace, residual, best-trajectory residual, and orthogonality accuracy near `double` and `single` precision limits (`tolerance = 0`).
- [`benchmark_lobpcg_solvers.m`](benchmark_lobpcg_solvers.m): Accuracy-gated head-to-head comparison of `lobpcg` (sparse and matrix-free function handles) against built-in `eigs` and dense `eig` on SciPy's ill-conditioned `MikotaPair` (with `single`-precision tridiagonal Cholesky preconditioning), direct `Sakurai`, and Cholesky-inverse `Sakurai` benchmarks.

## Running Tests and Benchmarks

### MATLAB
```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'C:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg' `
  -batch 'test_lobpcg; test_lobpcg_input_formats'
```

```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'C:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg' `
  -batch 'benchmark_lobpcg_solvers'
```

### GNU Octave
```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'C:/Users/uurun/Documents/GitHub/blopex/blopex_tools/matlab/lobpcg' `
  --eval 'test_lobpcg; test_lobpcg_input_formats'
```

```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'C:/Users/uurun/Documents/GitHub/blopex/blopex_tools/matlab/lobpcg' `
  --eval 'benchmark_lobpcg_solvers'
```

## Reference
- A. V. Knyazev, *Toward the Optimal Preconditioned Eigensolver: Locally Optimal Block Preconditioned Conjugate Gradient Method*, SIAM Journal on Scientific Computing 23(2): 517–541 (2001). DOI: [10.1137/S1064827500366124](https://doi.org/10.1137/S1064827500366124)
