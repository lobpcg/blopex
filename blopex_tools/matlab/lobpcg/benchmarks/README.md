# LOBPCG Benchmarks

Performance, accuracy, and cross-solver benchmarks for [`../lobpcg.m`](../lobpcg.m), verified in **MATLAB R2026b** and **GNU Octave 10.2.0**.

Each benchmark automatically prioritizes the parent [`lobpcg/`](../README.md) directory (and [`../../laplacian/`](../../laplacian) where needed) on the path and restores caller path, warning, and RNG state via `onCleanup`.

## Benchmark Suites

- [`benchmark_lobpcg_3d.m`](benchmark_lobpcg_3d.m):
  - Compares unpreconditioned vs. modified incomplete-Cholesky (`ichol(..., struct('michol', 'on'))`) preconditioned LOBPCG on 3-D Dirichlet Laplacians (`[49 50 51]` and `[50 50 50]`, block sizes `4` and `19`, tolerance `1e-8`) generated once per grid via [`laplacian_nd.m`](../../laplacian/laplacian_nd.m).
  - Reports timing, iteration counts (Rayleigh-Ritz steps of the loop), eigenvalue/subspace/residual/orthogonality accuracy, and accuracy-gated speedups (`accuracyPassed`, `speedupValid`, `iterationReductionFactor`, `solverSpeedup`, `totalSpeedup`).
- [`benchmark_lobpcg_attainable_accuracy.m`](benchmark_lobpcg_attainable_accuracy.m):
  - Runs 16 cases across `[49 50 51]` and `[50 50 50]`, block sizes `4` and `19`, `double` and `single` precision, and unpreconditioned vs. `ichol`-preconditioned modes with `tolerance = 0`.
  - Records final eigenvalue, subspace, residual, and orthogonality errors alongside pre-stagnation best-trajectory residual norms (`minMaxResidualNorm`, and `bestResidualIteration` as a number of Rayleigh-Ritz steps) and $\log_{10}$ (`dex`) deltas against the saved baseline.
- [`benchmark_lobpcg_constraints.m`](benchmark_lobpcg_constraints.m):
  - Benchmarks `lobpcg` under non-invariant linear constraints $Y^* B x = 0$ across four problem families (18 cases total):
    1. `laplacian_2d_constrained` (grid `[30 32]`, $n = 960$, $m \in \{4, 10\}$, $s = 4$): 2-D Dirichlet Laplacian with polynomial constraints `[1, x, y, x*y]`, unpreconditioned vs. MIC(0) preconditioned against exact dense `eig(Q'*A*Q)`.
    2. `generalized_fem_constrained` (grid `[30 32]`, $n = 960$, $m \in \{4, 10\}$, $s = 4$): 2-D Q1 FEM stiffness $A$ and non-diagonal consistent mass matrix $B$, unpreconditioned vs. MIC(0)(A) preconditioned against exact dense `eig(Q'*A*Q, Q'*B*Q)`.
    3. `laplacian_3d_constrained` (grid `[24 25 26]`, $n = 15{,}600$, $m \in \{4, 10\}$, $s = 4$): 3-D Dirichlet Laplacian with polynomial constraints `[1, x, y, z]`, unpreconditioned vs. MIC(0) preconditioned with cross-solver eigenvalue agreement verification.
    4. `mikota_constrained` ($n \in \{256, 512\}$, $m = 6$, $s = 3$): generalized `MikotaPair` with polynomial constraints `[1, t, t^2]` and a `single`-precision tridiagonal Cholesky preconditioner, comparing sparse and matrix-free `lobpcg` against exact projected dense `eig`.
  - Gates every run on convergence (`failureFlag == 0`), projected residual norm, normalized constraint violation $\| \hat{Y}^* B X \|_F$, $B$-orthonormality $\| X^* B X - I \|_F$, and eigenvalue accuracy before reporting speedups.
- [`benchmark_lobpcg_solvers.m`](benchmark_lobpcg_solvers.m):
  - Head-to-head accuracy-gated comparison of `lobpcg` (both sparse matrix and matrix-free function-handle forms) against SciPy's `lobpcg`, built-in `eigs`, and dense `eig` on three ill-conditioned benchmark families adapted from SciPy's `sparse_linalg_lobpcg.py`:
    1. `MikotaPair` ($n \in \{128, 256, 512, 1024, 2048\}$, $m = 10$): generalized pair with exact eigenvalues $1^2, \dots, m^2$ and an FP32-computed tridiagonal Cholesky factor applied via FP64 triangular solves (`double` sparse solves in MATLAB/Octave; `dpbtrs` via `cho_solve_banded` in SciPy) for `lobpcg`.
    2. `Sakurai` direct ($n = 50$, $m = 3$): 5-diagonal SPD operator with $O(n^4)$ condition number.
    3. `Sakurai` inverse ($n \in \{500, 1000\}$, $m = 3$): exact sparse Cholesky inverse iteration comparing `lobpcg` on $-S^{-1}$, `eigs` (`'la'`) on $S^{-1}$, and dense `eig` on $S$.
  - The `scipy_lobpcg` rows run `scipy.sparse.linalg.lobpcg` through [`scipy_lobpcg_runner.py`](scipy_lobpcg_runner.py) in a Python subprocess, with each problem set up as in SciPy's own benchmark. This needs no Python interface, so it works in MATLAB and GNU Octave alike. The Python executable is `BLOPEX_PYTHON` if that environment variable is set, otherwise `python` on the system path; if it cannot run SciPy, these rows are skipped. The runner sets `OPENBLAS_NUM_THREADS=1` before importing NumPy. The threaded OpenBLAS 0.3.27 in NumPy 2.0.0 and SciPy 1.13.1 returned wrong products of a tall block and a small matrix when the CPUs were busy. The default problems are too small for OpenBLAS to thread anyway, so this changes none of their results. The references were made with SciPy 1.18.1 and NumPy 2.5.5 on Python 3.15. SciPy 1.13.1 and 1.17.1 gave identical results; 1.18.1 changes some SciPy iteration counts and errors by BLAS and LAPACK rounding, though no accuracy check outcome. Set `BLOPEX_PYTHON` to compare with another SciPy.
  - SciPy runs `maxiter + 1` Rayleigh-Ritz steps, so it gets `maxiter = maxIterations - 1`, and its iteration count, the Rayleigh-Ritz steps of its loop, is read from its history the same way as for `lobpcg`, up to its best iterate, with which that history ends. Its `failureFlag` is 1 if its final residual norms exceed the tolerance (or are `NaN`), as for `lobpcg`, and its times are measured in Python, without the start-up and the data transfer.

## Reproducibility and JSON Artifacts

- **Bit-identical cross-runtime seeding:** All benchmarks generate initial vectors with a deterministic IEEE-754 integer-exact congruential generator (`make_initial_vectors`) seeded per problem/grid/block so MATLAB and GNU Octave start from identical vectors.
- **Runtime-specific JSON outputs:** Default runs read/create runtime-tagged baselines beside each script (`*_reference_matlab.json` in MATLAB, `*_reference_octave.json` in Octave) and overwrite the corresponding `*_diff.json` file. Existing baselines are never overwritten automatically; identical reference and diff paths are rejected; reference entries are matched only when full configuration metadata agree.
- **Octave sub-epsilon JSON preservation:** Small non-zero values below `eps('double')` are preserved accurately when serialized by GNU Octave's `jsonencode`.
- Legacy untagged baselines (`benchmark_lobpcg_3d_reference.json`, `benchmark_lobpcg_attainable_accuracy_reference.json`, and their `*_diff.json` files) are retained here for historical comparison.

## Running the Benchmarks

### MATLAB
```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'C:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg\benchmarks' `
  -batch 'benchmark_lobpcg_constraints'
```

```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'C:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg\benchmarks' `
  -batch 'benchmark_lobpcg_solvers'
```

```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'C:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg\benchmarks' `
  -batch 'benchmark_lobpcg_3d'
```

```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'C:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg\benchmarks' `
  -batch 'benchmark_lobpcg_attainable_accuracy'
```

### GNU Octave
```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'C:/Users/uurun/Documents/GitHub/blopex/blopex_tools/matlab/lobpcg/benchmarks' `
  --eval 'benchmark_lobpcg_constraints'
```

```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'C:/Users/uurun/Documents/GitHub/blopex/blopex_tools/matlab/lobpcg/benchmarks' `
  --eval 'benchmark_lobpcg_solvers'
```

```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'C:/Users/uurun/Documents/GitHub/blopex/blopex_tools/matlab/lobpcg/benchmarks' `
  --eval 'benchmark_lobpcg_3d'
```

```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'C:/Users/uurun/Documents/GitHub/blopex/blopex_tools/matlab/lobpcg/benchmarks' `
  --eval 'benchmark_lobpcg_attainable_accuracy'
```
