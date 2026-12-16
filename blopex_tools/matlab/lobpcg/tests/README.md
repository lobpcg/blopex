# LOBPCG Unit Tests

Unit and consistency test suites for [`../lobpcg.m`](../lobpcg.m), verified in **MATLAB R2026b** (including Parallel Computing Toolbox `codistributed` arrays) and **GNU Octave 10.2.0**.

Both suites automatically prioritize the parent [`lobpcg/`](../README.md) directory on the path (restoring the caller's path on exit) and verify that `which('lobpcg')` resolves to `../lobpcg.m`.

## Test Suites

- [`test_lobpcg.m`](test_lobpcg.m) (**54 tests** in MATLAB and GNU Octave):
  - Input validation and error identifiers (missing/non-numeric/fat inputs, undersized problems, duplicate matrices/constraints, rank-deficient constrained inputs, non-positive-definite $B$, invalid operators).
  - Diagnostic warnings (`TooManyInputs`, `TooManyScalarInputs`, `TooManyStringFunctionHandleInputs`, `ResidualNotFullRank`, `SparsityInconsistent`) and verbosity levels (`0`, `1`, `2`).
  - Operator, preconditioner, and constraint forms: full/sparse matrices, function handles, character-name functions, standard and generalized problems, invariant and non-invariant linear constraints, and final residual-norm verification.
  - Numerical and SciPy-derived coverage: degenerate identity regression, `ElasticRod` non-diagonal tridiagonal generalized FEM, 1-D Neumann Laplacian / Fiedler vector (exact zero eigenvalue) and largest eigenpairs via `-A`, dense generalized complex Hermitian and `single`-complex problems, tight `single`-precision negative spectra, mixed `double`/`single` operators and preconditioners, `MikotaPair` (matrix-free + `single`-precision Cholesky preconditioner), direct and Cholesky-inverse `Sakurai`, low-rank PSD and nonsymmetric graceful exits, exact `maxIterations` history-endpoint lengths, explicit Gram-matrix path, and badly scaled initial vector columns.
- [`test_lobpcg_input_formats.m`](test_lobpcg_input_formats.m) (**31 passed** in MATLAB; **25 passed, 6 skipped** in GNU Octave):
  - Verifies numerical consistency against a full `double` reference across `double`, `single`, and `complex` inputs (full, sparse individual/all inputs, function handles, character names), plus 6 mixed-format / mixed-precision cases (sparse + handle/character mixes, `double` $A/B/Y$ with `single` $X$, `single` $A$ with `double` $X/B/Y$, complex $A/X/Y$ with real $B$, and `single` complex) and MATLAB `codistributed` arrays.
  - Unsupported runtime cases (sparse `single` matrices in GNU Octave and `codistributed` arrays when Parallel Computing Toolbox is unavailable) are reported separately as `skipped`.

## Running the Tests

### MATLAB
```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'C:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg\tests' `
  -batch 'test_lobpcg; test_lobpcg_input_formats'
```

### GNU Octave
```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'C:/Users/uurun/Documents/GitHub/blopex/blopex_tools/matlab/lobpcg/tests' `
  --eval 'test_lobpcg; test_lobpcg_input_formats'
```
