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
- [`tests/test_lobpcg.m`](tests/test_lobpcg.m): Core unit-test suite (**73 tests** in MATLAB and GNU Octave).
- [`tests/test_lobpcg_input_formats.m`](tests/test_lobpcg_input_formats.m): Numerical consistency suite across input formats, mixed precisions, non-invariant generalized constraints, and `codistributed` arrays (**36 passed** in MATLAB; **30 passed, 6 skipped** in GNU Octave).

### Benchmarks (`benchmarks/`)
See [`benchmarks/README.md`](benchmarks/README.md) for full details, JSON artifact conventions, and command examples:
- [`benchmarks/benchmark_lobpcg_3d.m`](benchmarks/benchmark_lobpcg_3d.m): 3-D Dirichlet Laplacian unpreconditioned vs. modified incomplete-Cholesky (`ichol`) speedup benchmark with accuracy gating.
- [`benchmarks/benchmark_lobpcg_attainable_accuracy.m`](benchmarks/benchmark_lobpcg_attainable_accuracy.m): Attainable accuracy near `double` and `single` precision limits (`tolerance = 0`).
- [`benchmarks/benchmark_lobpcg_constraints.m`](benchmarks/benchmark_lobpcg_constraints.m): Non-invariant linear constraints benchmark across 2-D/3-D Laplacians, 2-D generalized FEM with non-diagonal consistent mass matrices, and generalized `MikotaPair` with `single`-precision preconditioning.
- [`benchmarks/benchmark_lobpcg_solvers.m`](benchmarks/benchmark_lobpcg_solvers.m): Accuracy-gated head-to-head comparison of `lobpcg` (sparse and matrix-free) against `eigs` and dense `eig` on `MikotaPair`, direct `Sakurai`, and inverse `Sakurai`.

## Algorithm Improvements

### Unified Non-Invariant Linear Constraints (`lobpcg.m`)

Previously, [`lobpcg.m`](lobpcg.m) split linear constraint handling between a hard-coded default `CONVENTIONAL_CONSTRAINTS` branch and an unreachable, dormant `SYMMETRIC_CONSTRAINTS` branch. That legacy design worked reliably only when the constraint subspace $\operatorname{span}(Y)$ was $(A, B)$-invariant (for example, coordinate vectors or exact eigenvectors), and failed on general **non-invariant** constraints $Y^* B x = 0$:

- **Stalled residual norms (`CONVENTIONAL_CONSTRAINTS`):** At a constrained eigenpair $(x, \lambda)$ in $\mathcal{S} = \{v : Y^* B v = 0\} = C^\perp$ (where $C = B Y$, or $C = Y$ when $B = I$), the KKT optimality condition is $A x - \lambda B x = B Y \mu \in \operatorname{span}(C)$. When $\operatorname{span}(Y)$ is not $(A, B)$-invariant, $B Y \mu \neq 0$ even at an exact constrained eigenpair. Measuring `residualNorms` on the unprojected residual $r_{\mathrm{raw}} = A x - \lambda B x$ therefore stalled at $\|B Y \mu\|_2 = O(1)$, preventing `failureFlag == 0` convergence and blocking the high-accuracy `explicitGramFlag` path.
- **Broken generalized and preconditioned descent (`CONVENTIONAL_CONSTRAINTS`):** Applying $P_B T r_{\mathrm{raw}} = (I - Y (Y^* B Y)^{-1} Y^* B)\, T r_{\mathrm{raw}}$ when $B \neq c I$ or $T \neq B^{-1}$ neither vanished at $r_{\mathrm{raw}} = B Y \mu$ nor remained symmetric positive definite on $\mathcal{S}$, causing stagnation or convergence to inaccurate eigenvalues.
- **Incomplete dormant branch (`SYMMETRIC_CONSTRAINTS`):** The unreachable branch lacked dual projection of frozen residuals, Euclidean projected residual measurement prior to $P_T^*$, primal $P_T$ re-projection after $T$, primal $P_B$ projection of initial `blockVectorX`, `mygather` support, and basis drift control.

Both legacy constants and branches have been removed and replaced by a single unified constrained formulation (`hasConstraints = ~isempty(blockVectorY)`):

1. **Constraint Basis Validation & Preprocessing:**
   - Column-normalizes `blockVectorY` (rejecting zero or non-finite columns with `BLOPEX:lobpcg:ConstraintsNotFullRank`), verifies $G_{YB} = Y^* B Y$ via Cholesky when $B \neq I$, and builds a Euclidean-orthonormal basis $Q_C$ ($Q_C^* Q_C = I_s$) for $\operatorname{span}(C)$ via column-scaled Cholesky QR applied twice (CholeskyQR2), which keeps $Q_C$ orthonormal to working precision also for ill-conditioned constraints, where a single pass left the projections inaccurate and the iterations stagnated (raising `BLOPEX:lobpcg:ConstraintsNotFullRank` if rank-deficient).
   - Keeps only $Q_C$, plus $Y$ when $B \neq I$, as constraint bases. Since $B Y = Q_C R_C D_C$, with the product $R_C$ of the two Cholesky factors and the column norms $D_C$ from building $Q_C$, $P_B$ applies $B Y$ through $Q_C$ and this $s \times s$ factor, so $B Y$ is not stored, and neither is $Y$ when $B = I$. This takes up to 4 arrays of the size of $Y$ instead of 5.
   - Precomputes $A Q_C$ (standard) or $A Y$ (generalized) once using a single $s$-column operator evaluation.
   - When `operatorT` is supplied, precomputes $T Q_C$ (widened to `double` when $Q_C$ is `double` and `operatorT` returns `single`, preserving full `double` projection accuracy in mixed-precision solves) and $G_T = Q_C^* T Q_C$ (symmetrized when Hermitian within $10^{-6}$ relative Frobenius tolerance).
   - Projects initial `blockVectorX` $B$-orthogonally onto $\mathcal{S}$ via two-pass DGKS $P_B$ and detects post-projection rank collapse (both column-norm collapse and scale-invariant Cholesky pivot collapse), raising `BLOPEX:lobpcg:ConstraintsTooTight` (standard) or `BLOPEX:lobpcg:InitialNotFullRank` (generalized).

2. **Dual Orthogonal Residual Projection:**
   - On every iteration, all columns of `blockVectorR` (active and frozen) are projected onto $C^\perp$ via two-pass DGKS $P_C = I - Q_C Q_C^*$ **before** measuring `residualNorms` and updating `activeMask`.
   - `residualNorms` therefore equals the exact minimum 2-norm constrained residual $\min_\mu \|A x - \lambda B x - B Y \mu\|_2$, which vanishes at constrained eigenpairs for both invariant and non-invariant $Y$ and restores accurate convergence flagging, locking, and `explicitGramFlag` activation.

3. **Symmetric Schur-Complement Projected Preconditioner:**
   - When `operatorT` is provided, active projected residuals are preconditioned with the saddle-point Schur-complement operator $P_T T P_T^*$:

     $$
     P_T^* = I - Q_C G_T^{-1} (T Q_C)^*, \qquad P_T = I - (T Q_C) G_T^{-1} Q_C^*,
     $$

     applying $P_T^*$ before `operatorT` and two-pass DGKS $P_T$ after `operatorT`.
   - Because $P_T^* P_C = P_T^*$ identically, applying $P_C$ first eliminates the $O(1)$ Lagrange-multiplier component without catastrophic cancellation, while $P_T T P_T^*$ maps into $\mathcal{S} = C^\perp$, remains Hermitian positive definite on $\mathcal{S}$ for any HPD $T$, and reduces directly to $P_C$ in the unpreconditioned ($T = I$) case.
   - If $G_T$ is singular or not finite, as for a preconditioner that already projects out the constraints ($T Q_C = 0$), `lobpcg.m` warns (`BLOPEX:lobpcg:PreconditionerSingularOnConstraints`) and applies $P_C T P_C$ instead.

4. **Zero-Matvec Basis Drift Stabilization & Postprocessing:**
   - Because $A x_* - \lambda_* B x_* = B Y \mu \neq 0$ for non-invariant constraints, even an $O(\varepsilon)$ leak $\delta = Q_C^* v$ in $[X, R, P]$ produces an $O(\delta)$ first-order Rayleigh-Ritz gradient toward the forbidden subspace $\operatorname{span}(Y)$ that can amplify exponentially across re-orthonormalization steps during prolonged iterations (e.g., `tolerance = 0`).
   - Using the precomputed $A Q_C$ / $A Y$, `lobpcg.m` re-projects `blockVectorR` (and `blockVectorBR`) after `gramRBR` normalization, `blockVectorP` (and `blockVectorAP`, `blockVectorBP`) after `gramPBP` normalization, and `blockVectorX` (and `blockVectorAX`, `blockVectorBX`) after each Rayleigh-Ritz update via two-pass DGKS $P_B$ at **zero additional operator matvecs**.
   - Postprocessing re-projects `blockVectorX` onto $\mathcal{S}$ before the final exact Rayleigh-Ritz step and applies two-pass $P_C$ to the final residual before reporting `Final Residual Norms`.

5. **Format & Precision Compatibility:**
   - Preserves sparse `double` storage where inputs are sparse, safely densifies sparse constraint bases when mixed with `single` dense operators/vectors, and remains compatible with MATLAB Parallel Computing Toolbox `codistributed` arrays.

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
