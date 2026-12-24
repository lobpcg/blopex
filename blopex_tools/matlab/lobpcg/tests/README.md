# LOBPCG Unit Tests

Unit and consistency test suites for [`../lobpcg.m`](../lobpcg.m), verified in **MATLAB R2026b** (including Parallel Computing Toolbox `codistributed` arrays) and **GNU Octave 10.2.0**.

Both suites automatically prioritize the parent [`lobpcg/`](../README.md) directory on the path (restoring the caller's path on exit) and verify that `which('lobpcg')` resolves to `../lobpcg.m`.

## Test Suites

- [`test_lobpcg.m`](test_lobpcg.m) (**78 tests** in MATLAB and GNU Octave):
  - Input validation and error identifiers (missing/non-numeric/fat inputs, undersized problems, duplicate matrices/constraints, rank-deficient/zero/non-finite constraints, rank-deficient constrained initial vectors, non-positive-definite $B$, invalid operators, invalid `maxIterations`, `residualTolerance`, and `verbosityLevel`, function operators returning arrays of a wrong size, and a non-finite initial Gram matrix), function names given as string scalars, empty strings acting as `[]` placeholders, and integer initial vectors, constraints, and operator matrices converted to `double`.
  - Diagnostic warnings (`TooManyInputs`, `TooManyScalarInputs`, `TooManyStringFunctionHandleInputs`, `SparsityInconsistent` and its absence without constraints, `IllConditioning` on restart, `PreconditionerSingularOnConstraints`, and `GramNotPositiveDefinite` on a restart, a stop, and a skipped final Rayleigh–Ritz step, the in-loop ones by fault injection into a copy of `lobpcg.m`, and on a stop and a skipped final step for non-finite Gram matrices from an operator returning `NaN`) and verbosity levels (`0`, `1`, `2`).
  - Operator, preconditioner, and constraint forms: full/sparse matrices, function handles, character-name functions, standard and generalized problems, invariant and non-invariant linear constraints (unpreconditioned and preconditioned standard and generalized FEM with non-diagonal mass matrices, complex Hermitian, `single` and mixed-precision `MikotaPair`, badly scaled and rank-deficient constraints, forced-iteration drift stability at `tol = 0`, and ill-conditioned `Sakurai`), and final projected residual-norm verification.
  - Numerical and SciPy-derived coverage: degenerate identity regression, `ElasticRod` non-diagonal tridiagonal generalized FEM, 1-D Neumann Laplacian / Fiedler vector (exact zero eigenvalue) and largest eigenpairs via `-A`, dense generalized complex Hermitian and `single`-complex problems, a tight `single`-precision tolerance on a negative spectrum (at the floor of the residual norms, so checking that the final residual norms stay within 4 times the tolerance rather than `failureFlag == 0`, as SciPy ignores its warnings there), nearly dependent constraints (condition number about $3 \cdot 10^6$, with and without $B$, at the standard tolerance), mixed `double`/`single` operators and preconditioners, `MikotaPair` (matrix-free + `single`-precision Cholesky preconditioner), direct and Cholesky-inverse `Sakurai`, the retry with $A X$ recomputed when the residuals computed from the updated $A X$ are nearly dependent (`single` `Sakurai`, 2000 steps at tolerance $10^{-9}$, which stops early without the retry), low-rank PSD and nonsymmetric graceful exits, exact `maxIterations` history-endpoint lengths including `maxIterations = 0`, histories with one column per Rayleigh–Ritz step ending with the postprocessed eigenvalues and residual norms (as in SciPy), `failureFlag` set from those final residual norms (as SciPy warns), explicit Gram-matrix path, and badly scaled initial vector columns.
  - Running out of space, as `test_laplacian_coordinate_start`, `test_perturbed_projector` and `test_perturbed_projector_constraints` in SciPy, on the same matrices and initial vectors: the 1-D Laplacian ($n = 100$) from the first $k = 2, 3, 4$ coordinate vectors, whose residuals are all multiples of $e_{k+1}$, and orthogonal projectors of rank $n - d$ with their spectrum spread by $\varepsilon$ (eigenvectors from the discrete sine transform), from starts in, or near, the invariant subspace of the $d < 2k$ smallest eigenvalues, where the residuals span at most $d - k < k$ directions; two of the projector cases also with constraints (two eigenvectors of the cluster near 1, which leave the $k$ smallest eigenvalues in place), with and without $B = 2 I$, checking also $Y^* B X = 0$. The tests require convergence (`failureFlag == 0`) and accurate eigenvalues. Before `lobpcg.m` went on in the space that is left (December 2026), it stopped with `ResidualNotFullRank`, or, when the Cholesky factorization of the residuals' Gram matrix passed although it was numerically singular, returned eigenvalues with relative errors of $1.7 \cdot 10^6$ (with AVX512 in MATLAB, and in GNU Octave). A preconditioner that collapses the residuals to rank one checks that `lobpcg.m` goes on with the one direction left, without `ResidualNotFullRank`, and that the Ritz values do not increase.
- [`test_lobpcg_input_formats.m`](test_lobpcg_input_formats.m) (**36 passed** in MATLAB; **30 passed, 6 skipped** in GNU Octave):
  - Verifies numerical consistency against full `double` references across `double`, `single`, and `complex` inputs (full, sparse individual/all inputs, function handles, character names), plus 6 mixed-format / mixed-precision cases (sparse + handle/character mixes, `double` $A/B/Y$ with `single` $X$, `single` $A$ with `double` $X/B/Y$, complex $A/X/Y$ with real $B$, and `single` complex), 5 non-invariant generalized constraint cases (non-scalar tridiagonal SPD $B$, $T = A^{-1}$, 2-column non-invariant $Y$ across `double` full/all-sparse, function-handle, `single` full, and `complex` full), and MATLAB `codistributed` arrays (including all-`codistributed` non-invariant generalized inputs).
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
