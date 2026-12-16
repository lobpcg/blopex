# LOBPCG Benchmarks

Performance, accuracy, and cross-solver benchmarks for [`../lobpcg.m`](../lobpcg.m), verified in **MATLAB R2026b** and **GNU Octave 10.2.0**.

Each benchmark automatically prioritizes the parent [`lobpcg/`](../README.md) directory (and [`../../laplacian/`](../../laplacian) where needed) on the path and restores caller path, warning, and RNG state via `onCleanup`.

## Benchmark Suites

- [`benchmark_lobpcg_3d.m`](benchmark_lobpcg_3d.m):
  - Compares unpreconditioned vs. modified incomplete-Cholesky (`ichol(..., struct('michol', 'on'))`) preconditioned LOBPCG on 3-D Dirichlet Laplacians (`[49 50 51]` and `[50 50 50]`, block sizes `4` and `19`, tolerance `1e-8`) generated once per grid via [`laplacian_nd.m`](../../laplacian/laplacian_nd.m).
  - Reports timing, iteration counts, eigenvalue/subspace/residual/orthogonality accuracy, and accuracy-gated speedups (`accuracyPassed`, `speedupValid`, `iterationReductionFactor`, `solverSpeedup`, `totalSpeedup`).
- [`benchmark_lobpcg_attainable_accuracy.m`](benchmark_lobpcg_attainable_accuracy.m):
  - Runs 16 cases across `[49 50 51]` and `[50 50 50]`, block sizes `4` and `19`, `double` and `single` precision, and unpreconditioned vs. `ichol`-preconditioned modes with `tolerance = 0`.
  - Records final eigenvalue, subspace, residual, and orthogonality errors alongside pre-stagnation best-trajectory residual norms (`minMaxResidualNorm`, `bestResidualIteration`) and $\log_{10}$ (`dex`) deltas against the saved baseline.
- [`benchmark_lobpcg_solvers.m`](benchmark_lobpcg_solvers.m):
  - Head-to-head accuracy-gated comparison of `lobpcg` (both sparse matrix and matrix-free function-handle forms) against built-in `eigs` and dense `eig` on three ill-conditioned benchmark families adapted from SciPy's `sparse_linalg_lobpcg.py`:
    1. `MikotaPair` ($n \in \{128, 256, 512, 1024, 2048\}$, $m = 10$): generalized pair with exact eigenvalues $1^2, \dots, m^2$ and `single`-precision tridiagonal Cholesky preconditioning for `lobpcg`.
    2. `Sakurai` direct ($n = 50$, $m = 3$): 5-diagonal SPD operator with $O(n^4)$ condition number.
    3. `Sakurai` inverse ($n \in \{500, 1000\}$, $m = 3$): exact sparse Cholesky inverse iteration comparing `lobpcg` on $-S^{-1}$, `eigs` (`'la'`) on $S^{-1}$, and dense `eig` on $S$.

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
