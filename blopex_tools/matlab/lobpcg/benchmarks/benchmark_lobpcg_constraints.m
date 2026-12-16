function results = benchmark_lobpcg_constraints(gridSizes2D, gridSizes3D, ...
    blockSizes, mikotaSizes, referenceJsonPath, diffJsonPath)
%BENCHMARK_LOBPCG_CONSTRAINTS Benchmark LOBPCG under non-invariant constraints.
%
%   RESULTS = BENCHMARK_LOBPCG_CONSTRAINTS() benchmarks LOBPCG on four
%   problem families with non-invariant linear constraints Y'*B*x = 0:
%
%     1. laplacian_2d_constrained (grid [30 32], n = 960, s = 4):
%        2-D Dirichlet 5-point Laplacian with polynomial constraints
%        [1, x, y, x*y], comparing unpreconditioned LOBPCG against MIC(0)
%        preconditioned LOBPCG and exact dense eig(Q'*A*Q).
%     2. generalized_fem_constrained (grid [30 32], n = 960, s = 4):
%        2-D Q1 tensor-product FEM stiffness matrix A and non-diagonal
%        consistent mass matrix B with polynomial constraints Y'*B*x = 0,
%        comparing unpreconditioned LOBPCG against MIC(0)(A) preconditioned
%        LOBPCG and exact dense eig(Q'*A*Q, Q'*B*Q).
%     3. laplacian_3d_constrained (grid [24 25 26], n = 15600, s = 4):
%        3-D Dirichlet 7-point Laplacian with polynomial constraints
%        [1, x, y, z], comparing unpreconditioned LOBPCG against MIC(0)
%        preconditioned LOBPCG and verifying projected residuals,
%        constraint orthogonality, and unprec/prec eigenvalue agreement.
%     4. mikota_constrained (n = [256 512], m = 6, s = 3):
%        Generalized MikotaPair (K, M) with polynomial constraints
%        [1, t, t^2] and a single-precision tridiagonal Cholesky
%        preconditioner, comparing sparse and matrix-free LOBPCG against
%        exact dense eig(Q'*K*Q, Q'*M*Q).
%
%   RESULTS = BENCHMARK_LOBPCG_CONSTRAINTS(GRIDSIZES2D, GRIDSIZES3D,
%   BLOCKSIZES, MIKOTASIZES, REFERENCEJSONPATH, DIFFJSONPATH) overrides the
%   default problem sizes and JSON baseline/diff paths. Empty arguments []
%   select defaults; pass NaN for any family size argument to skip that
%   problem family.
%
%   ACCURACY AND CONSTRAINT GATING
%   Every LOBPCG solve checks convergence (failureFlag == 0), projected
%   residual norm <= residualGate, normalized constraint violation
%   ||Y_hat'*B*X||_F <= constraintGate, B-orthonormality
%   ||X'*B*X - I||_F <= orthogonalityGate, and eigenvalue accuracy versus
%   exact dense eig (or unprec/prec agreement on the 3-D problem). Speedups
%   are reported only when both baseline and preconditioned runs pass.
%
%   REFERENCE AND DIFF FILES
%   Default JSON outputs are runtime-tagged beside this file:
%   benchmark_lobpcg_constraints_reference_matlab.json (MATLAB) or
%   benchmark_lobpcg_constraints_reference_octave.json (GNU Octave) and
%   their corresponding *_diff.json files. Existing baselines are never
%   overwritten automatically, identical reference and diff paths are
%   rejected, and reference cases are matched on full configuration metadata.
%
%   Windows PowerShell with MATLAB:
%       & 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
%         -sd 'C:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg\benchmarks' `
%         -batch 'benchmark_lobpcg_constraints'
%
%   Windows PowerShell with Octave:
%       & 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
%         --quiet `
%         --path 'C:/Users/uurun/Documents/GitHub/blopex/blopex_tools/matlab/lobpcg/benchmarks' `
%         --eval 'benchmark_lobpcg_constraints'

if nargin < 1 || isempty(gridSizes2D)
    gridSizes2D = {[30, 32]};
elseif isnumeric(gridSizes2D) && isscalar(gridSizes2D) && isnan(gridSizes2D)
    gridSizes2D = {};
elseif isnumeric(gridSizes2D)
    gridSizes2D = {reshape(double(gridSizes2D), 1, [])};
end
if nargin < 2 || isempty(gridSizes3D)
    gridSizes3D = {[24, 25, 26]};
elseif isnumeric(gridSizes3D) && isscalar(gridSizes3D) && isnan(gridSizes3D)
    gridSizes3D = {};
elseif isnumeric(gridSizes3D)
    gridSizes3D = {reshape(double(gridSizes3D), 1, [])};
end
if nargin < 3 || isempty(blockSizes)
    blockSizes = [4, 10];
end
if nargin < 4 || isempty(mikotaSizes)
    mikotaSizes = [256, 512];
elseif isscalar(mikotaSizes) && isnan(mikotaSizes)
    mikotaSizes = [];
end
if nargin < 5
    referenceJsonPath = '';
end
if nargin < 6
    diffJsonPath = '';
end

blockSizes = reshape(double(blockSizes), 1, []);
mikotaSizes = reshape(double(mikotaSizes), 1, []);
referenceJsonPath = normalize_json_path(referenceJsonPath);
diffJsonPath = normalize_json_path(diffJsonPath);

scriptFolder = fileparts(mfilename('fullpath'));
if isempty(referenceJsonPath)
    referenceJsonPath = fullfile(scriptFolder, sprintf( ...
        'benchmark_lobpcg_constraints_reference_%s.json', benchmark_runtime_tag()));
end
if isempty(diffJsonPath)
    diffJsonPath = make_diff_path(referenceJsonPath);
end
assert_distinct_json_paths(referenceJsonPath, diffJsonPath);

lobpcgFolder = fileparts(scriptFolder);
currentPathEntries = strsplit(path, pathsep);
addedLobpcgFolder = ~any(strcmp(currentPathEntries, lobpcgFolder));
if addedLobpcgFolder
    addpath(lobpcgFolder, '-begin');
end
pathCleanup = onCleanup(@() remove_path_if_added(lobpcgFolder, addedLobpcgFolder));
rehash;
resolvedLobpcgPath = which('lobpcg');
expectedLobpcgPath = fullfile(lobpcgFolder, 'lobpcg.m');
assert(strcmpi(resolvedLobpcgPath, expectedLobpcgPath), ...
    'Expected LOBPCG at %s but runtime resolved it to %s.', ...
    expectedLobpcgPath, resolvedLobpcgPath);

rngState = rng;
rngCleanup = onCleanup(@() rng(rngState));

cases = {};
for gridIdx = 1:numel(gridSizes2D)
    gridShape = reshape(double(gridSizes2D{gridIdx}), 1, []);
    assert(numel(gridShape) == 2 && all(gridShape >= 4), ...
        '2-D grids must be [nx, ny] with nx, ny >= 4.');
    cases = [cases, run_2d_laplacian_cases(gridShape, blockSizes, 3100 + 20 * gridIdx)]; %#ok<AGROW>
    cases = [cases, run_2d_fem_cases(gridShape, blockSizes, 3200 + 20 * gridIdx)]; %#ok<AGROW>
end
for gridIdx = 1:numel(gridSizes3D)
    gridShape = reshape(double(gridSizes3D{gridIdx}), 1, []);
    assert(numel(gridShape) == 3 && all(gridShape >= 4), ...
        '3-D grids must be [nx, ny, nz] with nx, ny, nz >= 4.');
    cases = [cases, run_3d_laplacian_cases(gridShape, blockSizes, 3300 + 20 * gridIdx)]; %#ok<AGROW>
end
for idx = 1:numel(mikotaSizes)
    n = mikotaSizes(idx);
    cases = [cases, run_mikota_constrained_cases(n, 3400 + idx)]; %#ok<AGROW>
end

if isempty(cases)
    results = struct([]);
    return
end
results = [cases{:}];
update_reference_and_diff(results, referenceJsonPath, diffJsonPath);
clear pathCleanup rngCleanup
end

function cases = run_2d_laplacian_cases(gridShape, blockSizes, baseSeed)
nx = gridShape(1);
ny = gridShape(2);
n = nx * ny;
tolerance = 1e-8;
unprecMaxIter = 1000;
precMaxIter = 200;
accuracyTol = 1e-6;

[operatorA, constraints] = build_2d_laplacian_problem(nx, ny);
constraintCount = size(constraints, 2);

setupTimer = tic;
cholL = ichol(operatorA, struct('michol', 'on'));
precFn = @(vectors) cholL' \ (cholL \ vectors);
precSetupSeconds = toc(setupTimer);

nullBasis = null(constraints');
exactAll = sort(real(eig(nullBasis' * full(operatorA) * nullBasis)));

cases = {};
for bIdx = 1:numel(blockSizes)
    m = blockSizes(bIdx);
    seed = baseSeed + bIdx;
    initialVectors = make_initial_vectors(n, m, seed);
    exactValues = exactAll(1:m);

    fprintf('\n2-D Laplacian non-invariant constraints (grid %s, n=%d, m=%d, s=%d, seed=%d)\n', ...
        mat2str(gridShape), n, m, constraintCount, seed);

    unprecRecord = run_constrained_lobpcg_case('laplacian_2d_constrained', ...
        n, m, constraintCount, seed, 'unpreconditioned', ...
        operatorA, [], [], constraints, initialVectors, ...
        tolerance, unprecMaxIter, accuracyTol, exactValues, 0);

    precRecord = run_constrained_lobpcg_case('laplacian_2d_constrained', ...
        n, m, constraintCount, seed, 'mic0_preconditioned', ...
        operatorA, [], precFn, constraints, initialVectors, ...
        tolerance, precMaxIter, accuracyTol, exactValues, precSetupSeconds);

    [unprecRecord, precRecord] = attach_pair_speedup(unprecRecord, precRecord);
    print_pair_speedup(unprecRecord, precRecord);
    cases = [cases, {unprecRecord, precRecord}]; %#ok<AGROW>
end
end

function cases = run_2d_fem_cases(gridShape, blockSizes, baseSeed)
nx = gridShape(1);
ny = gridShape(2);
n = nx * ny;
tolerance = 1e-8;
unprecMaxIter = 1000;
precMaxIter = 200;
accuracyTol = 1e-6;

[stiffnessA, massB, constraints] = build_2d_fem_problem(nx, ny);
constraintCount = size(constraints, 2);

setupTimer = tic;
cholL = ichol(stiffnessA, struct('michol', 'on'));
precFn = @(vectors) cholL' \ (cholL \ vectors);
precSetupSeconds = toc(setupTimer);

nullBasis = null((full(massB) * constraints)');
exactAll = sort(real(eig( ...
    nullBasis' * full(stiffnessA) * nullBasis, ...
    nullBasis' * full(massB) * nullBasis)));

cases = {};
for bIdx = 1:numel(blockSizes)
    m = blockSizes(bIdx);
    seed = baseSeed + bIdx;
    initialVectors = make_initial_vectors(n, m, seed);
    exactValues = exactAll(1:m);

    fprintf('\n2-D FEM generalized non-invariant constraints (grid %s, n=%d, m=%d, s=%d, seed=%d)\n', ...
        mat2str(gridShape), n, m, constraintCount, seed);

    unprecRecord = run_constrained_lobpcg_case('generalized_fem_constrained', ...
        n, m, constraintCount, seed, 'unpreconditioned', ...
        stiffnessA, massB, [], constraints, initialVectors, ...
        tolerance, unprecMaxIter, accuracyTol, exactValues, 0);

    precRecord = run_constrained_lobpcg_case('generalized_fem_constrained', ...
        n, m, constraintCount, seed, 'mic0_preconditioned', ...
        stiffnessA, massB, precFn, constraints, initialVectors, ...
        tolerance, precMaxIter, accuracyTol, exactValues, precSetupSeconds);

    [unprecRecord, precRecord] = attach_pair_speedup(unprecRecord, precRecord);
    print_pair_speedup(unprecRecord, precRecord);
    cases = [cases, {unprecRecord, precRecord}]; %#ok<AGROW>
end
end

function cases = run_3d_laplacian_cases(gridShape, blockSizes, baseSeed)
nx = gridShape(1);
ny = gridShape(2);
nz = gridShape(3);
n = nx * ny * nz;
tolerance = 1e-8;
unprecMaxIter = 1500;
precMaxIter = 300;
accuracyTol = 1e-6;

[operatorA, constraints] = build_3d_laplacian_problem(nx, ny, nz);
constraintCount = size(constraints, 2);

setupTimer = tic;
cholL = ichol(operatorA, struct('michol', 'on'));
precFn = @(vectors) cholL' \ (cholL \ vectors);
precSetupSeconds = toc(setupTimer);

cases = {};
for bIdx = 1:numel(blockSizes)
    m = blockSizes(bIdx);
    seed = baseSeed + bIdx;
    initialVectors = make_initial_vectors(n, m, seed);

    fprintf('\n3-D Laplacian non-invariant constraints (grid %s, n=%d, m=%d, s=%d, seed=%d)\n', ...
        mat2str(gridShape), n, m, constraintCount, seed);

    [unprecRecord, unprecValues] = run_constrained_lobpcg_case( ...
        'laplacian_3d_constrained', n, m, constraintCount, seed, ...
        'unpreconditioned', operatorA, [], [], constraints, initialVectors, ...
        tolerance, unprecMaxIter, accuracyTol, [], 0);

    [precRecord, precValues] = run_constrained_lobpcg_case( ...
        'laplacian_3d_constrained', n, m, constraintCount, seed, ...
        'mic0_preconditioned', operatorA, [], precFn, constraints, initialVectors, ...
        tolerance, precMaxIter, accuracyTol, [], precSetupSeconds);

    % Cross-check unpreconditioned vs preconditioned eigenvalues on large 3-D grid.
    absDiff = max(abs(unprecValues - precValues));
    relDiff = max(abs(unprecValues - precValues) ./ max(abs(precValues), 1));
    unprecRecord.maxAbsoluteEigenvalueError = absDiff;
    unprecRecord.maxRelativeEigenvalueError = relDiff;
    precRecord.maxAbsoluteEigenvalueError = absDiff;
    precRecord.maxRelativeEigenvalueError = relDiff;
    agreementPassed = all(isfinite(unprecValues)) && all(isfinite(precValues)) && ...
        (relDiff <= accuracyTol);
    unprecRecord.accuracyPassed = unprecRecord.accuracyPassed && agreementPassed;
    precRecord.accuracyPassed = precRecord.accuracyPassed && agreementPassed;
    if ~unprecRecord.accuracyPassed
        unprecRecord.validTotalSeconds = NaN;
    end
    if ~precRecord.accuracyPassed
        precRecord.validTotalSeconds = NaN;
    end
    fprintf('  Unprec vs MIC(0) eigenvalue agreement: max-abs %.3e, max-rel %.3e\n', ...
        absDiff, relDiff);

    [unprecRecord, precRecord] = attach_pair_speedup(unprecRecord, precRecord);
    print_pair_speedup(unprecRecord, precRecord);
    cases = [cases, {unprecRecord, precRecord}]; %#ok<AGROW>
end
end

function cases = run_mikota_constrained_cases(n, seed)
m = 6;
tolerance = 1e-6;
maxIter = 80;
accuracyTol = 1e-5;

[Ksparse, Msparse, Kfun, Mfun, d0, d1, constraints] = ...
    build_mikota_constrained_problem(n);
constraintCount = size(constraints, 2);
initialVectors = make_initial_vectors(n, m, seed);

Kdense = full(Ksparse);
Mdense = full(Msparse);
eigTimer = tic;
nullBasis = null((Mdense * constraints)');
exactAll = sort(real(eig( ...
    nullBasis' * Kdense * nullBasis, ...
    nullBasis' * Mdense * nullBasis)));
eigSeconds = toc(eigTimer);
exactValues = exactAll(1:m);

setupTimer = tic;
precSingle = make_tridiag_single_chol_preconditioner(d0, d1);
precSetupSeconds = toc(setupTimer);

fprintf('\nMikotaPair non-invariant constraints (n=%d, m=%d, s=%d, seed=%d)\n', ...
    n, m, constraintCount, seed);

eigRecord = struct( ...
    'problem', 'mikota_constrained', ...
    'matrixOrder', n, ...
    'blockSize', m, ...
    'constraintCount', constraintCount, ...
    'seed', seed, ...
    'solverMode', 'dense_projected_eig', ...
    'tolerance', 0, ...
    'maxIterations', 0, ...
    'accuracyTolerance', accuracyTol, ...
    'iterationCount', NaN, ...
    'failureFlag', 0, ...
    'lastWarningId', '', ...
    'setupSeconds', 0, ...
    'solverSeconds', eigSeconds, ...
    'totalSeconds', eigSeconds, ...
    'validTotalSeconds', eigSeconds, ...
    'speedupVsBaseline', 1, ...
    'speedupValid', true, ...
    'maxAbsoluteEigenvalueError', 0, ...
    'maxRelativeEigenvalueError', 0, ...
    'maxProjectedResidualNorm', 0, ...
    'constraintViolation', 0, ...
    'orthogonalityError', 0, ...
    'accuracyPassed', true);
fprintf('  %-24s [PASS]: total %.4f s (exact projected dense eig)\n', ...
    'dense_projected_eig', eigSeconds);

sparseRecord = run_constrained_lobpcg_case('mikota_constrained', ...
    n, m, constraintCount, seed, 'single_chol_sparse', ...
    Ksparse, Msparse, precSingle, constraints, initialVectors, ...
    tolerance, maxIter, accuracyTol, exactValues, precSetupSeconds);

matrixFreeRecord = run_constrained_lobpcg_case('mikota_constrained', ...
    n, m, constraintCount, seed, 'single_chol_matrix_free', ...
    Kfun, Mfun, precSingle, constraints, initialVectors, ...
    tolerance, maxIter, accuracyTol, exactValues, precSetupSeconds, ...
    Ksparse, Msparse);

if sparseRecord.accuracyPassed
    sparseRecord.speedupVsBaseline = eigSeconds / max(sparseRecord.totalSeconds, eps('double'));
    sparseRecord.speedupValid = true;
end
if matrixFreeRecord.accuracyPassed
    matrixFreeRecord.speedupVsBaseline = eigSeconds / max(matrixFreeRecord.totalSeconds, eps('double'));
    matrixFreeRecord.speedupValid = true;
end
fprintf('  Speedup vs dense projected eig: sparse %.2fx, matrix-free %.2fx\n', ...
    sparseRecord.speedupVsBaseline, matrixFreeRecord.speedupVsBaseline);

cases = {eigRecord, sparseRecord, matrixFreeRecord};
end

function [record, computedValues] = run_constrained_lobpcg_case( ...
        problem, n, m, constraintCount, seed, solverMode, ...
        operatorA, operatorB, preconditioner, constraints, initialVectors, ...
        tolerance, maxIterations, accuracyTolerance, exactValues, setupSeconds, ...
        evalA, evalB)
if nargin < 17 || isempty(evalA)
    evalA = operatorA;
end
if nargin < 18
    evalB = operatorB;
end

warningState = warning;
warningCleanup = onCleanup(@() warning(warningState));
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    mean(1);
    warning('off', 'Octave:language-extension');
end
warning('off', 'all');
lastwarn('', '');

solveTimer = tic;
if isempty(operatorB) && isempty(preconditioner)
    [eigenvectors, eigenvalues, failureFlag, lambdaHistory] = lobpcg( ...
        initialVectors, operatorA, constraints, tolerance, maxIterations, 0);
elseif isempty(operatorB)
    [eigenvectors, eigenvalues, failureFlag, lambdaHistory] = lobpcg( ...
        initialVectors, operatorA, [], preconditioner, constraints, ...
        tolerance, maxIterations, 0);
elseif isempty(preconditioner)
    [eigenvectors, eigenvalues, failureFlag, lambdaHistory] = lobpcg( ...
        initialVectors, operatorA, operatorB, constraints, ...
        tolerance, maxIterations, 0);
elseif isnumeric(operatorB)
    [eigenvectors, eigenvalues, failureFlag, lambdaHistory] = lobpcg( ...
        initialVectors, operatorA, operatorB, constraints, preconditioner, ...
        tolerance, maxIterations, 0);
else
    [eigenvectors, eigenvalues, failureFlag, lambdaHistory] = lobpcg( ...
        initialVectors, operatorA, operatorB, preconditioner, constraints, ...
        tolerance, maxIterations, 0);
end
solverSeconds = toc(solveTimer);
[~, lastWarningId] = lastwarn;
clear warningCleanup

computedValues = real(double(eigenvalues(:)));
[computedValues, order] = sort(computedValues);
eigenvectors = double(eigenvectors(:, order));
% Iterations as counted before lobpcg's histories gained the residuals of
% the last iterate and the postprocessing column: Rayleigh-Ritz steps + 1,
% at most maxIterations.
iterationCount = min(size(lambdaHistory, 2) - 1, maxIterations);

% Evaluate projected residual, normalized constraint violation, and B-orthonormality.
ax = evalA * eigenvectors;
normY = bsxfun(@rdivide, constraints, sqrt(sum(constraints .^ 2, 1)));
if isempty(evalB)
    rawResiduals = ax - bsxfun(@times, eigenvectors, computedValues');
    constraintSpace = normY;
    constraintViolation = norm(normY' * eigenvectors, 'fro');
    orthogonalityError = norm(eigenvectors' * eigenvectors - eye(m), 'fro');
else
    bx = evalB * eigenvectors;
    rawResiduals = ax - bsxfun(@times, bx, computedValues');
    constraintSpace = evalB * normY;
    constraintViolation = norm(normY' * bx, 'fro');
    orthogonalityError = norm(eigenvectors' * bx - eye(m), 'fro');
end
[orthoBasis, ~] = qr(constraintSpace, 0);
projectedResiduals = rawResiduals;
for pass = 1:2
    projectedResiduals = projectedResiduals - ...
        orthoBasis * (orthoBasis' * projectedResiduals);
end
maxProjectedResidualNorm = max(sqrt(sum(abs(projectedResiduals) .^ 2, 1)));

if isempty(exactValues)
    maxAbsError = NaN;
    maxRelError = NaN;
    eigenvalueGatePassed = true;
else
    maxAbsError = max(abs(exactValues(:) - computedValues));
    maxRelError = max(abs(exactValues(:) - computedValues) ./ ...
        max(abs(exactValues(:)), 1));
    eigenvalueGatePassed = maxRelError <= accuracyTolerance;
end

residualGate = max(10 * tolerance, 1e-12);
constraintGate = 1e-10;
orthogonalityGate = 1e-10;
accuracyPassed = (failureFlag == 0) && ...
    all(isfinite(computedValues)) && ...
    eigenvalueGatePassed && ...
    (maxProjectedResidualNorm <= residualGate) && ...
    (constraintViolation <= constraintGate) && ...
    (orthogonalityError <= orthogonalityGate);

totalSeconds = setupSeconds + solverSeconds;
if accuracyPassed
    validTotalSeconds = totalSeconds;
else
    validTotalSeconds = NaN;
end

record = struct( ...
    'problem', problem, ...
    'matrixOrder', n, ...
    'blockSize', m, ...
    'constraintCount', constraintCount, ...
    'seed', seed, ...
    'solverMode', solverMode, ...
    'tolerance', tolerance, ...
    'maxIterations', maxIterations, ...
    'accuracyTolerance', accuracyTolerance, ...
    'iterationCount', iterationCount, ...
    'failureFlag', failureFlag, ...
    'lastWarningId', lastWarningId, ...
    'setupSeconds', setupSeconds, ...
    'solverSeconds', solverSeconds, ...
    'totalSeconds', totalSeconds, ...
    'validTotalSeconds', validTotalSeconds, ...
    'speedupVsBaseline', NaN, ...
    'speedupValid', false, ...
    'maxAbsoluteEigenvalueError', maxAbsError, ...
    'maxRelativeEigenvalueError', maxRelError, ...
    'maxProjectedResidualNorm', maxProjectedResidualNorm, ...
    'constraintViolation', constraintViolation, ...
    'orthogonalityError', orthogonalityError, ...
    'accuracyPassed', accuracyPassed);

if accuracyPassed
    gateText = 'PASS';
else
    gateText = 'FAIL';
end
fprintf(['  %-24s [%s]: total %.4f s (setup %.4f s, solve %.4f s), ', ...
    'iters %4d, flag %d, proj-res %.2e, Y''BX %.2e, eig-rel %.2e\n'], ...
    solverMode, gateText, totalSeconds, setupSeconds, solverSeconds, ...
    iterationCount, failureFlag, maxProjectedResidualNorm, ...
    constraintViolation, maxRelError);
end

function [baselineRecord, precRecord] = attach_pair_speedup(baselineRecord, precRecord)
speedupValid = baselineRecord.accuracyPassed && precRecord.accuracyPassed;
baselineRecord.speedupVsBaseline = 1;
baselineRecord.speedupValid = speedupValid;
precRecord.speedupValid = speedupValid;
if speedupValid
    precRecord.speedupVsBaseline = baselineRecord.totalSeconds / ...
        max(precRecord.totalSeconds, eps('double'));
else
    precRecord.speedupVsBaseline = NaN;
end
end

function print_pair_speedup(baselineRecord, precRecord)
if precRecord.speedupValid
    iterFactor = baselineRecord.iterationCount / max(1, precRecord.iterationCount);
    solveSpeedup = baselineRecord.solverSeconds / max(precRecord.solverSeconds, eps('double'));
    fprintf('  Preconditioner speedup: %.2fx iterations, %.2fx solve time, %.2fx total time\n', ...
        iterFactor, solveSpeedup, precRecord.speedupVsBaseline);
else
    fprintf('  Preconditioner speedup: invalidated (one or more solvers failed accuracy gate)\n');
end
end

function [operatorA, constraints] = build_2d_laplacian_problem(nx, ny)
ex = ones(nx, 1);
ey = ones(ny, 1);
dx = spdiags([-ex, 2 * ex, -ex], -1:1, nx, nx);
dy = spdiags([-ey, 2 * ey, -ey], -1:1, ny, ny);
operatorA = kron(speye(ny), dx) + kron(dy, speye(nx));
[X, Y] = ndgrid(linspace(-1, 1, nx), linspace(-1, 1, ny));
x = X(:);
y = Y(:);
constraints = [ones(nx * ny, 1), x, y, x .* y];
end

function [stiffnessA, massB, constraints] = build_2d_fem_problem(nx, ny)
ex = ones(nx, 1);
ey = ones(ny, 1);
kx = spdiags([-ex, 2 * ex, -ex], -1:1, nx, nx);
ky = spdiags([-ey, 2 * ey, -ey], -1:1, ny, ny);
mx = spdiags([ex / 6, 4 * ex / 6, ex / 6], -1:1, nx, nx);
my = spdiags([ey / 6, 4 * ey / 6, ey / 6], -1:1, ny, ny);
stiffnessA = kron(my, kx) + kron(ky, mx);
massB = kron(my, mx);
[X, Y] = ndgrid(linspace(-1, 1, nx), linspace(-1, 1, ny));
x = X(:);
y = Y(:);
constraints = [ones(nx * ny, 1), x, y, x .* y];
end

function [operatorA, constraints] = build_3d_laplacian_problem(nx, ny, nz)
ex = ones(nx, 1);
ey = ones(ny, 1);
ez = ones(nz, 1);
dx = spdiags([-ex, 2 * ex, -ex], -1:1, nx, nx);
dy = spdiags([-ey, 2 * ey, -ey], -1:1, ny, ny);
dz = spdiags([-ez, 2 * ez, -ez], -1:1, nz, nz);
ix = speye(nx);
iy = speye(ny);
iz = speye(nz);
operatorA = kron(iz, kron(iy, dx)) + kron(iz, kron(dy, ix)) + kron(dz, kron(iy, ix));
[X, Y, Z] = ndgrid(linspace(-1, 1, nx), linspace(-1, 1, ny), linspace(-1, 1, nz));
constraints = [ones(nx * ny * nz, 1), X(:), Y(:), Z(:)];
end

function [Ksparse, Msparse, Kfun, Mfun, d0, d1, constraints] = ...
        build_mikota_constrained_problem(n)
d0 = (2 * n - 1:-2:1)';
d1 = -(n - 1:-1:1)';
mDiag = 1 ./ (1:n)';
Ksparse = spdiags([[d1; 0], d0, [0; d1]], -1:1, n, n);
Msparse = spdiags(mDiag, 0, n, n);
Kfun = @(x) apply_mikota_k(d0, d1, x);
Mfun = @(x) bsxfun(@times, mDiag, x);
t = linspace(-1, 1, n)';
constraints = [ones(n, 1), t, t .^ 2];
end

function precFn = make_tridiag_single_chol_preconditioner(d0, d1)
n = numel(d0);
l0 = zeros(n, 1, 'single');
l1 = zeros(n - 1, 1, 'single');
l0(1) = sqrt(single(d0(1)));
for idx = 1:n - 1
    l1(idx) = single(d1(idx)) / l0(idx);
    l0(idx + 1) = sqrt(single(d0(idx + 1)) - l1(idx) * l1(idx));
end
LsingleAsSparse = spdiags([[double(l1); 0], double(l0)], [-1, 0], n, n);
precFn = @(x) single(LsingleAsSparse' \ (LsingleAsSparse \ double(x)));
end

function y = apply_mikota_k(d0, d1, x)
y = bsxfun(@times, d0, x);
y(1:end - 1, :) = y(1:end - 1, :) + bsxfun(@times, d1, x(2:end, :));
y(2:end, :) = y(2:end, :) + bsxfun(@times, d1, x(1:end - 1, :));
end

function vectors = make_initial_vectors(rowCount, columnCount, seed)
% Deterministic IEEE-754 integer-exact quadratic congruential generator
% producing bit-identical initial vectors in MATLAB and GNU Octave.
modulus = 67108859;
indices = (1:(rowCount * columnCount))';
state1 = mod(indices * 48271 + double(seed) * 69621, modulus);
state1 = mod(state1 .* state1 + indices + 12345, modulus);
state2 = mod(state1 .* state1 + state1 + 67890, modulus);
state3 = mod(state2 .* state2 + state1 + 54321, modulus);
u1 = state1 / modulus - 0.5;
u2 = state2 / modulus - 0.5;
u3 = state3 / modulus - 0.5;
vectors = reshape(2 * (u1 + u2 + u3), rowCount, columnCount);
end

function update_reference_and_diff(currentResults, referencePath, diffPath)
assert_distinct_json_paths(referencePath, diffPath);
if exist(referencePath, 'file') == 2
    reference = jsondecode(fileread(referencePath));
else
    write_constraint_reference(currentResults, referencePath);
    reference = jsondecode(fileread(referencePath));
end
diffReport = compare_constraint_benchmarks(currentResults, reference);
print_constraint_diff(diffReport, referencePath);
write_json_file(diffReport, diffPath);
fprintf('Saved constraint benchmark diff: %s\n', diffPath);
end

function write_constraint_reference(results, filePath)
reference = struct( ...
    'schemaVersion', 1, ...
    'benchmarkName', 'LOBPCG non-invariant constraints benchmark', ...
    'generatedAt', benchmark_timestamp(), ...
    'runtime', benchmark_runtime_name(), ...
    'matlabVersion', version, ...
    'cases', {results});
write_json_file(reference, filePath);
fprintf('Saved constraint benchmark reference: %s\n', filePath);
end

function diffReport = compare_constraint_benchmarks(currentResults, referenceStruct)
if isstruct(referenceStruct) && isfield(referenceStruct, 'cases')
    referenceCases = referenceStruct.cases;
    if isfield(referenceStruct, 'generatedAt')
        referenceGeneratedAt = referenceStruct.generatedAt;
    else
        referenceGeneratedAt = '';
    end
else
    referenceCases = referenceStruct;
    referenceGeneratedAt = '';
end

comparisonTemplate = struct( ...
    'problem', '', 'matrixOrder', 0, 'blockSize', 0, 'constraintCount', 0, ...
    'seed', NaN, 'solverMode', '', 'tolerance', NaN, 'maxIterations', NaN, ...
    'accuracyTolerance', NaN, 'referenceFound', false, ...
    'totalSecondsDelta', NaN, 'totalSecondsRatio', NaN, ...
    'iterationCountDelta', NaN, 'maxProjectedResidualNormDelta', NaN, ...
    'constraintViolationDelta', NaN, 'maxRelativeEigenvalueErrorDelta', NaN, ...
    'accuracyPassedChanged', false);
comparisons = repmat(comparisonTemplate, 1, numel(currentResults));
referenceMatched = false(1, numel(referenceCases));

for currentIndex = 1:numel(currentResults)
    current = currentResults(currentIndex);
    matchIndex = [];
    for referenceIndex = 1:numel(referenceCases)
        if referenceMatched(referenceIndex)
            continue
        end
        reference = referenceCases(referenceIndex);
        if is_matching_constraint_case(current, reference)
            matchIndex = referenceIndex;
            break
        end
    end
    comparisons(currentIndex).problem = current.problem;
    comparisons(currentIndex).matrixOrder = current.matrixOrder;
    comparisons(currentIndex).blockSize = current.blockSize;
    comparisons(currentIndex).constraintCount = current.constraintCount;
    comparisons(currentIndex).seed = current.seed;
    comparisons(currentIndex).solverMode = current.solverMode;
    comparisons(currentIndex).tolerance = current.tolerance;
    comparisons(currentIndex).maxIterations = current.maxIterations;
    comparisons(currentIndex).accuracyTolerance = current.accuracyTolerance;
    comparisons(currentIndex).referenceFound = ~isempty(matchIndex);
    if ~isempty(matchIndex)
        referenceMatched(matchIndex) = true;
        reference = referenceCases(matchIndex);
        comparisons(currentIndex).totalSecondsDelta = ...
            current.totalSeconds - reference.totalSeconds;
        comparisons(currentIndex).totalSecondsRatio = ...
            current.totalSeconds / max(reference.totalSeconds, eps('double'));
        comparisons(currentIndex).iterationCountDelta = ...
            current.iterationCount - get_optional_numeric_field(reference, 'iterationCount');
        comparisons(currentIndex).maxProjectedResidualNormDelta = ...
            current.maxProjectedResidualNorm - ...
            get_optional_numeric_field(reference, 'maxProjectedResidualNorm');
        comparisons(currentIndex).constraintViolationDelta = ...
            current.constraintViolation - ...
            get_optional_numeric_field(reference, 'constraintViolation');
        comparisons(currentIndex).maxRelativeEigenvalueErrorDelta = ...
            current.maxRelativeEigenvalueError - ...
            get_optional_numeric_field(reference, 'maxRelativeEigenvalueError');
        comparisons(currentIndex).accuracyPassedChanged = ...
            logical(current.accuracyPassed) ~= logical(reference.accuracyPassed);
    end
end

unmatched = find(~referenceMatched);
referenceOnly = repmat(struct('problem', '', 'matrixOrder', 0, ...
    'blockSize', 0, 'constraintCount', 0, 'seed', NaN, 'solverMode', '', ...
    'tolerance', NaN, 'maxIterations', NaN, 'accuracyTolerance', NaN), ...
    1, numel(unmatched));
for index = 1:numel(unmatched)
    item = referenceCases(unmatched(index));
    referenceOnly(index) = struct( ...
        'problem', item.problem, ...
        'matrixOrder', double(item.matrixOrder), ...
        'blockSize', double(item.blockSize), ...
        'constraintCount', get_optional_numeric_field(item, 'constraintCount'), ...
        'seed', get_optional_numeric_field(item, 'seed'), ...
        'solverMode', item.solverMode, ...
        'tolerance', get_optional_numeric_field(item, 'tolerance'), ...
        'maxIterations', get_optional_numeric_field(item, 'maxIterations'), ...
        'accuracyTolerance', get_optional_numeric_field(item, 'accuracyTolerance'));
end

diffReport = struct( ...
    'schemaVersion', 1, ...
    'generatedAt', benchmark_timestamp(), ...
    'referenceGeneratedAt', referenceGeneratedAt, ...
    'runtime', benchmark_runtime_name(), ...
    'matlabVersion', version, ...
    'comparisons', comparisons, ...
    'referenceOnly', referenceOnly);
end

function tf = is_matching_constraint_case(current, reference)
tf = false;
requiredFields = {'problem', 'matrixOrder', 'blockSize', 'constraintCount', ...
    'seed', 'solverMode', 'tolerance', 'maxIterations', 'accuracyTolerance'};
for idx = 1:numel(requiredFields)
    if ~isfield(reference, requiredFields{idx})
        return
    end
end
tf = strcmp(current.problem, reference.problem) && ...
    isequal(double(current.matrixOrder), double(reference.matrixOrder)) && ...
    isequal(double(current.blockSize), double(reference.blockSize)) && ...
    isequal(double(current.constraintCount), double(reference.constraintCount)) && ...
    isequal(double(current.seed), double(reference.seed)) && ...
    strcmp(current.solverMode, reference.solverMode) && ...
    isequal(double(current.tolerance), double(reference.tolerance)) && ...
    isequal(double(current.maxIterations), double(reference.maxIterations)) && ...
    abs(double(current.accuracyTolerance) - double(reference.accuracyTolerance)) <= ...
        1e-12 * max(1, abs(double(current.accuracyTolerance)));
end

function value = get_optional_numeric_field(structure, fieldName)
if isstruct(structure) && isfield(structure, fieldName) && ...
        ~isempty(structure.(fieldName))
    value = double(structure.(fieldName));
else
    value = NaN;
end
end

function print_constraint_diff(report, referencePath)
fprintf('\nConstraint benchmark deltas versus %s\n', referencePath);
for index = 1:numel(report.comparisons)
    item = report.comparisons(index);
    fprintf('  %-28s n=%5d m=%2d %-23s: ', ...
        item.problem, item.matrixOrder, item.blockSize, item.solverMode);
    if item.referenceFound
        fprintf('time %+.4f s (%.2fx), iters %+.0f, gate-changed %d\n', ...
            item.totalSecondsDelta, item.totalSecondsRatio, ...
            item.iterationCountDelta, item.accuracyPassedChanged);
    else
        fprintf('no matching reference\n');
    end
end
end

function write_json_file(value, filePath)
if exist('OCTAVE_VERSION', 'builtin')
    value = preserve_sub_eps_for_octave_json(value);
end
try
    jsonText = jsonencode(value, 'PrettyPrint', true);
catch
    jsonText = jsonencode(value);
end
if exist('OCTAVE_VERSION', 'builtin')
    jsonText = regexprep(jsonText, '"__SUBEPS_([^"]+)__"', '$1');
end
[fileId, message] = fopen(filePath, 'w');
assert(fileId ~= -1, 'Could not open JSON output file %s: %s', filePath, message);
fileCleanup = onCleanup(@() fclose(fileId));
fprintf(fileId, '%s\n', jsonText);
end

function value = preserve_sub_eps_for_octave_json(value)
if isstruct(value)
    fields = fieldnames(value);
    for elementIndex = 1:numel(value)
        for fieldIndex = 1:numel(fields)
            fieldName = fields{fieldIndex};
            value(elementIndex).(fieldName) = ...
                preserve_sub_eps_for_octave_json(value(elementIndex).(fieldName));
        end
    end
elseif iscell(value)
    for elementIndex = 1:numel(value)
        value{elementIndex} = preserve_sub_eps_for_octave_json(value{elementIndex});
    end
elseif isnumeric(value) && isscalar(value) && isreal(value) && ...
        isfinite(value) && value ~= 0 && abs(double(value)) < eps('double')
    value = sprintf('__SUBEPS_%.17g__', double(value));
end
end

function pathValue = normalize_json_path(pathValue)
if isempty(pathValue)
    pathValue = '';
elseif isstring(pathValue) && isscalar(pathValue)
    pathValue = char(pathValue);
elseif ~ischar(pathValue)
    error('BLOPEX:benchmark_lobpcg_constraints:InvalidJsonPath', ...
        'JSON paths must be character vectors or scalar strings.');
end
end

function filePath = make_diff_path(referencePath)
[folder, name, extension] = fileparts(referencePath);
if isempty(extension)
    extension = '.json';
end
runtimeSuffix = ['_', benchmark_runtime_tag()];
if numel(name) >= numel(runtimeSuffix) && ...
        strcmpi(name(end - numel(runtimeSuffix) + 1:end), runtimeSuffix)
    filePath = fullfile(folder, [name, '_diff', extension]);
else
    filePath = fullfile(folder, [name, '_diff', runtimeSuffix, extension]);
end
end

function assert_distinct_json_paths(referencePath, diffPath)
referencePath = normalize_json_path(referencePath);
diffPath = normalize_json_path(diffPath);
if isempty(referencePath) || isempty(diffPath)
    return
end
canonicalReference = canonicalize_json_path(referencePath);
canonicalDiff = canonicalize_json_path(diffPath);
if ispc
    pathsMatch = strcmpi(canonicalReference, canonicalDiff);
else
    pathsMatch = strcmp(canonicalReference, canonicalDiff);
end
if pathsMatch
    error('BLOPEX:benchmark_lobpcg_constraints:IdenticalJsonPaths', ...
        'Reference and diff JSON paths must refer to different files: %s', ...
        canonicalReference);
end
end

function canonicalPath = canonicalize_json_path(filePath)
filePath = strtrim(normalize_json_path(filePath));
if isempty(filePath)
    canonicalPath = '';
    return
end
if ~is_absolute_path(filePath)
    if ispc && (strncmp(filePath, '\', 1) || strncmp(filePath, '/', 1))
        currentFolder = pwd;
        filePath = [currentFolder(1:2), filePath];
    else
        filePath = fullfile(pwd, filePath);
    end
end
unifiedPath = strrep(filePath, '\', '/');
prefix = '';
if ispc
    if strncmp(unifiedPath, '//', 2)
        prefix = '//';
        unifiedPath = unifiedPath(3:end);
    elseif numel(unifiedPath) >= 2 && unifiedPath(2) == ':'
        prefix = unifiedPath(1:2);
        unifiedPath = unifiedPath(3:end);
    end
elseif strncmp(unifiedPath, '/', 1)
    prefix = '/';
    unifiedPath = unifiedPath(2:end);
end
rawParts = strsplit(unifiedPath, '/');
resolvedParts = {};
for partIndex = 1:numel(rawParts)
    part = rawParts{partIndex};
    if isempty(part) || strcmp(part, '.')
        continue
    elseif strcmp(part, '..')
        if ~isempty(resolvedParts)
            resolvedParts(end) = [];
        end
    else
        resolvedParts{end + 1} = part; %#ok<AGROW>
    end
end
if isempty(resolvedParts)
    joinedParts = '';
else
    joinedParts = strjoin(resolvedParts, '/');
end
if isempty(prefix)
    canonicalPath = joinedParts;
elseif strcmp(prefix, '/') || strcmp(prefix, '//')
    canonicalPath = [prefix, joinedParts];
else
    canonicalPath = [prefix, '/', joinedParts];
end
end

function tf = is_absolute_path(filePath)
if ispc
    tf = (numel(filePath) >= 2 && filePath(2) == ':') || ...
        strncmp(filePath, '\\', 2) || strncmp(filePath, '//', 2);
else
    tf = strncmp(filePath, '/', 1);
end
end

function timestamp = benchmark_timestamp()
if exist('OCTAVE_VERSION', 'builtin')
    timestamp = datestr(now, 30);
else
    timestamp = char(datetime("now", 'Format', "yyyyMMdd'T'HHmmss"));
end
end

function tag = benchmark_runtime_tag()
if exist('OCTAVE_VERSION', 'builtin')
    tag = 'octave';
else
    tag = 'matlab';
end
end

function name = benchmark_runtime_name()
if exist('OCTAVE_VERSION', 'builtin')
    name = 'Octave';
else
    name = 'MATLAB';
end
end

function remove_path_if_added(folder, wasAdded)
if wasAdded && ~strcmpi(folder, pwd)
    currentPathEntries = strsplit(path, pathsep);
    if any(strcmp(currentPathEntries, folder))
        rmpath(folder);
    end
end
end
