function results = benchmark_lobpcg_solvers(mikotaSizes, sakuraiSizes, ...
    sakuraiInverseSizes, referenceJsonPath, diffJsonPath)
%BENCHMARK_LOBPCG_SOLVERS Compare LOBPCG with SciPy's lobpcg, EIGS, and EIG on hard problems.
%
%   RESULTS = BENCHMARK_LOBPCG_SOLVERS() benchmarks LOBPCG (both sparse
%   matrix and matrix-free function-handle forms) against SciPy's lobpcg,
%   built-in EIGS, and dense EIG on three classic ill-conditioned benchmark
%   families adapted from SciPy's benchmarks/benchmarks/sparse_linalg_lobpcg.py:
%
%     1. MikotaPair (n = [128 256 512 1024 2048], m = 10):
%        Generalized mass-spring eigenproblem K*x = lambda*M*x with exact
%        eigenvalues 1^2, 2^2, ..., m^2. LOBPCG uses a single-precision
%        tridiagonal Cholesky preconditioner on the double-precision pair;
%        EIGS uses shift-invert ('sm') in double precision; EIG runs for
%        n <= 512.
%     2. Sakurai direct (n = [50], m = 3):
%        Ill-conditioned 5-diagonal SPD operator (condition number O(n^4))
%        with exact eigenvalues 16 * cos(0.5 * k * pi / (n + 1))^4.
%     3. Sakurai inverse (n = [500 1000], m = 3):
%        Inverse iteration via exact sparse Cholesky R = chol(S) comparing
%        LOBPCG on -S^(-1), EIGS ('la') on S^(-1), and dense EIG on S.
%
%   RESULTS = BENCHMARK_LOBPCG_SOLVERS(MIKOTASIZES, SAKURAISIZES,
%   SAKURAIINVERSESIZES, REFERENCEJSONPATH, DIFFJSONPATH) overrides the
%   default problem sizes and JSON baseline/diff paths. Empty arguments []
%   select defaults; pass NaN for a size list to skip that problem family.
%
%   SCIPY COMPARISON
%   Each family also runs scipy.sparse.linalg.lobpcg ('scipy_lobpcg') through
%   scipy_lobpcg_runner.py in a Python subprocess, set up as in SciPy's own
%   benchmark, so it needs no Python interface and works in MATLAB and GNU
%   Octave alike. The Python executable is BLOPEX_PYTHON if that environment
%   variable is set, else python on the system path; if it cannot run SciPy,
%   these rows are skipped. SciPy runs maxiter + 1 Rayleigh-Ritz steps, so it
%   gets maxiter = maxIterations - 1. Its iteration count, the Rayleigh-Ritz
%   steps of its loop, comes from its history as for LOBPCG, up to its best
%   iterate, with which that history ends; its failureFlag is 1 if its
%   final residual norms exceed the tolerance, as LOBPCG's (SciPy only
%   warns), and its times are measured in Python, without the start-up
%   and the data transfer.
%
%   ACCURACY GATING
%   Every run verifies max(abs(exact - computed) ./ exact) <= accuracyTolerance
%   using SciPy's scaling tolerances. Runs that fail the accuracy gate set
%   accuracyPassed = false and validTotalSeconds = NaN so unconverged runs
%   cannot report misleading timings.
%
%   REFERENCE AND DIFF FILES
%   Default JSON outputs are runtime-tagged beside this file:
%   benchmark_lobpcg_solvers_reference_matlab.json (MATLAB) or
%   benchmark_lobpcg_solvers_reference_octave.json (GNU Octave) and their
%   corresponding *_diff.json files. Existing baselines are never
%   overwritten automatically, identical reference and diff paths are
%   rejected, and reference cases are matched on full configuration metadata.
%
%   Windows PowerShell with MATLAB:
%       & 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
%         -sd 'C:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg\benchmarks' `
%         -batch 'benchmark_lobpcg_solvers'
%
%   Windows PowerShell with Octave:
%       & 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
%         --quiet `
%         --path 'C:/Users/uurun/Documents/GitHub/blopex/blopex_tools/matlab/lobpcg/benchmarks' `
%         --eval 'benchmark_lobpcg_solvers'

if nargin < 1 || isempty(mikotaSizes)
    mikotaSizes = [128, 256, 512, 1024, 2048];
elseif isscalar(mikotaSizes) && isnan(mikotaSizes)
    mikotaSizes = [];
end
if nargin < 2 || isempty(sakuraiSizes)
    sakuraiSizes = 50;
elseif isscalar(sakuraiSizes) && isnan(sakuraiSizes)
    sakuraiSizes = [];
end
if nargin < 3 || isempty(sakuraiInverseSizes)
    sakuraiInverseSizes = [500, 1000];
elseif isscalar(sakuraiInverseSizes) && isnan(sakuraiInverseSizes)
    sakuraiInverseSizes = [];
end
if nargin < 4
    referenceJsonPath = '';
end
if nargin < 5
    diffJsonPath = '';
end

mikotaSizes = reshape(double(mikotaSizes), 1, []);
sakuraiSizes = reshape(double(sakuraiSizes), 1, []);
sakuraiInverseSizes = reshape(double(sakuraiInverseSizes), 1, []);
referenceJsonPath = normalize_json_path(referenceJsonPath);
diffJsonPath = normalize_json_path(diffJsonPath);

scriptFolder = fileparts(mfilename('fullpath'));
if isempty(referenceJsonPath)
    referenceJsonPath = fullfile(scriptFolder, sprintf( ...
        'benchmark_lobpcg_solvers_reference_%s.json', solver_runtime_tag()));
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
useScipy = scipy_lobpcg_available();

cases = {};
for idx = 1:numel(mikotaSizes)
    n = mikotaSizes(idx);
    seed = 2100 + idx;
    familyCases = run_mikota_cases(n, seed, useScipy);
    cases = [cases, familyCases]; %#ok<AGROW>
end
for idx = 1:numel(sakuraiSizes)
    n = sakuraiSizes(idx);
    seed = 2200 + idx;
    familyCases = run_sakurai_direct_cases(n, seed, useScipy);
    cases = [cases, familyCases]; %#ok<AGROW>
end
for idx = 1:numel(sakuraiInverseSizes)
    n = sakuraiInverseSizes(idx);
    seed = 2300 + idx;
    familyCases = run_sakurai_inverse_cases(n, seed, useScipy);
    cases = [cases, familyCases]; %#ok<AGROW>
end

if isempty(cases)
    results = struct([]);
    return
end
results = [cases{:}];
update_reference_and_diff(results, referenceJsonPath, diffJsonPath);
clear pathCleanup rngCleanup
end

function cases = run_mikota_cases(n, seed, useScipy)
m = 10;
solverTol = 1e-4;
lobpcgMaxIter = 40;
eigsMaxIter = 50;
accuracyTol = m * (n ^ 3) * eps('double');
[Ksparse, Msparse, Kfun, Mfun, d0, d1, exactValues] = build_mikota_pair(n, m);
initialVectors = make_initial_vectors(n, m, seed);

fprintf('\nMikotaPair benchmark (n=%d, m=%d, seed=%d, accuracy tol=%.3e)\n', ...
    n, m, seed, accuracyTol);

cases = cell(1, 3 + double(n <= 512) + double(useScipy));
caseIdx = 0;

% 1. LOBPCG with sparse K, M and single-precision tridiagonal Cholesky preconditioner.
caseIdx = caseIdx + 1;
cases{caseIdx} = run_timed_solver('mikota', n, m, seed, 'lobpcg_sparse', ...
    solverTol, lobpcgMaxIter, accuracyTol, exactValues, ...
    @() solve_mikota_lobpcg(initialVectors, Ksparse, Msparse, d0, d1, ...
        solverTol, lobpcgMaxIter));

% 2. LOBPCG with matrix-free Kfun, Mfun and single-precision preconditioner.
caseIdx = caseIdx + 1;
cases{caseIdx} = run_timed_solver('mikota', n, m, seed, 'lobpcg_matrix_free', ...
    solverTol, lobpcgMaxIter, accuracyTol, exactValues, ...
    @() solve_mikota_lobpcg(initialVectors, Kfun, Mfun, d0, d1, ...
        solverTol, lobpcgMaxIter));

% 3. SciPy lobpcg with the float32 banded Cholesky preconditioner of K.
if useScipy
    caseIdx = caseIdx + 1;
    cases{caseIdx} = run_timed_solver('mikota', n, m, seed, 'scipy_lobpcg', ...
        solverTol, lobpcgMaxIter, accuracyTol, exactValues, ...
        @() solve_scipy_lobpcg('mikota', Ksparse, Msparse, initialVectors, ...
            solverTol, lobpcgMaxIter));
end

% 4. Built-in EIGS ('sm' shift-invert in double precision).
caseIdx = caseIdx + 1;
cases{caseIdx} = run_timed_solver('mikota', n, m, seed, 'eigs', ...
    solverTol, eigsMaxIter, accuracyTol, exactValues, ...
    @() solve_mikota_eigs(Ksparse, Msparse, m, solverTol, eigsMaxIter, ...
        initialVectors(:, 1)));

% 5. Dense EIG baseline for n <= 512.
if n <= 512
    Kdense = full(Ksparse);
    Mdense = full(Msparse);
    caseIdx = caseIdx + 1;
    cases{caseIdx} = run_timed_solver('mikota', n, m, seed, 'eig', ...
        0, 0, accuracyTol, exactValues, ...
        @() solve_dense_generalized_eig(Kdense, Mdense, m));
end
end

function cases = run_sakurai_direct_cases(n, seed, useScipy)
m = 3;
solverTol = 1e-9;
lobpcgMaxIter = 5000;
eigsMaxIter = 15000;
accuracyTol = 100 * (n ^ 3) * eps('double');
[Ssparse, Sfun, exactValues] = build_sakurai(n, m);
initialVectors = make_initial_vectors(n, m, seed);

fprintf('\nSakurai direct benchmark (n=%d, m=%d, seed=%d, accuracy tol=%.3e)\n', ...
    n, m, seed, accuracyTol);

cases = {};
cases{end + 1} = run_timed_solver('sakurai', n, m, seed, 'lobpcg_sparse', ...
    solverTol, lobpcgMaxIter, accuracyTol, exactValues, ...
    @() solve_lobpcg_standard(initialVectors, Ssparse, solverTol, lobpcgMaxIter));

cases{end + 1} = run_timed_solver('sakurai', n, m, seed, 'lobpcg_matrix_free', ...
    solverTol, lobpcgMaxIter, accuracyTol, exactValues, ...
    @() solve_lobpcg_standard(initialVectors, Sfun, solverTol, lobpcgMaxIter));

if useScipy
    cases{end + 1} = run_timed_solver('sakurai', n, m, seed, 'scipy_lobpcg', ...
        solverTol, lobpcgMaxIter, accuracyTol, exactValues, ...
        @() solve_scipy_lobpcg('sakurai', Ssparse, [], initialVectors, ...
            solverTol, lobpcgMaxIter));
end

cases{end + 1} = run_timed_solver('sakurai', n, m, seed, 'eigs', ...
    solverTol, eigsMaxIter, accuracyTol, exactValues, ...
    @() solve_sakurai_direct_eigs(Ssparse, m, solverTol, eigsMaxIter, ...
        initialVectors(:, 1)));

Sdense = full(Ssparse);
cases{end + 1} = run_timed_solver('sakurai', n, m, seed, 'eig', ...
    0, 0, accuracyTol, exactValues, ...
    @() solve_dense_standard_eig(Sdense, m));
end

function cases = run_sakurai_inverse_cases(n, seed, useScipy)
m = 3;
solverTol = 1e-9;
lobpcgMaxIter = 8;
eigsMaxIter = 20;
accuracyTol = 10 * (n ^ 3) * eps('double');
[Ssparse, ~, exactValues] = build_sakurai(n, m);
initialVectors = make_initial_vectors(n, m, seed);

fprintf('\nSakurai inverse benchmark (n=%d, m=%d, seed=%d, accuracy tol=%.3e)\n', ...
    n, m, seed, accuracyTol);

cases = {};
cases{end + 1} = run_timed_solver('sakurai_inverse', n, m, seed, 'lobpcg', ...
    solverTol, lobpcgMaxIter, accuracyTol, exactValues, ...
    @() solve_sakurai_inverse_lobpcg(initialVectors, Ssparse, solverTol, ...
        lobpcgMaxIter));

if useScipy
    cases{end + 1} = run_timed_solver('sakurai_inverse', n, m, seed, ...
        'scipy_lobpcg', solverTol, lobpcgMaxIter, accuracyTol, exactValues, ...
        @() solve_scipy_lobpcg('sakurai_inverse', Ssparse, [], initialVectors, ...
            solverTol, lobpcgMaxIter));
end

cases{end + 1} = run_timed_solver('sakurai_inverse', n, m, seed, 'eigs', ...
    solverTol, eigsMaxIter, accuracyTol, exactValues, ...
    @() solve_sakurai_inverse_eigs(Ssparse, n, m, solverTol, eigsMaxIter, ...
        initialVectors(:, 1)));

Sdense = full(Ssparse);
cases{end + 1} = run_timed_solver('sakurai_inverse', n, m, seed, 'eig', ...
    0, 0, accuracyTol, exactValues, ...
    @() solve_dense_standard_eig(Sdense, m));
end

function record = run_timed_solver(problem, n, m, seed, solverName, ...
        solverTolerance, maxIterations, accuracyTolerance, exactValues, solveFn)
warningState = warning;
warningCleanup = onCleanup(@() warning(warningState));
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    mean(1);
    warning('off', 'Octave:language-extension');
end
warning('off', 'all');
lastwarn('', '');

outcome = solveFn();
[~, lastWarningId] = lastwarn;
clear warningCleanup

computedValues = sort(real(double(outcome.eigenvalues(:))));
maxAbsError = max(abs(exactValues - computedValues));
maxRelError = max(abs(exactValues - computedValues) ./ ...
    max(abs(exactValues), eps('double')));
accuracyPassed = all(isfinite(computedValues)) && (maxRelError <= accuracyTolerance);
totalSeconds = outcome.setupSeconds + outcome.solverSeconds;
if accuracyPassed
    validTotalSeconds = totalSeconds;
else
    validTotalSeconds = NaN;
end

record = struct( ...
    'problem', problem, ...
    'matrixOrder', n, ...
    'blockSize', m, ...
    'seed', seed, ...
    'solver', solverName, ...
    'solverTolerance', solverTolerance, ...
    'maxIterations', maxIterations, ...
    'accuracyTolerance', accuracyTolerance, ...
    'iterationCount', outcome.iterationCount, ...
    'failureFlag', outcome.failureFlag, ...
    'lastWarningId', lastWarningId, ...
    'setupSeconds', outcome.setupSeconds, ...
    'solverSeconds', outcome.solverSeconds, ...
    'totalSeconds', totalSeconds, ...
    'validTotalSeconds', validTotalSeconds, ...
    'maxAbsoluteEigenvalueError', maxAbsError, ...
    'maxRelativeEigenvalueError', maxRelError, ...
    'accuracyPassed', accuracyPassed);

if accuracyPassed
    gateText = 'PASS';
else
    gateText = 'FAIL';
end
fprintf(['  %-19s [%s]: total %.4f s (setup %.4f s, solve %.4f s), ', ...
    'iters %d, flag %d, max-rel-err %.3e\n'], ...
    solverName, gateText, totalSeconds, outcome.setupSeconds, ...
    outcome.solverSeconds, outcome.iterationCount, outcome.failureFlag, ...
    maxRelError);
end

function outcome = solve_mikota_lobpcg(initialVectors, operatorK, operatorM, ...
        d0, d1, tol, maxIter)
setupTimer = tic;
precSingle = make_tridiag_single_chol_preconditioner(d0, d1);
setupSeconds = toc(setupTimer);

solveTimer = tic;
[~, values, failureFlag, lambdaHistory] = lobpcg(initialVectors, ...
    operatorK, operatorM, precSingle, tol, maxIter, 0);
solverSeconds = toc(solveTimer);

outcome = struct('eigenvalues', values, 'setupSeconds', setupSeconds, ...
    'solverSeconds', solverSeconds, ...
    'iterationCount', lobpcg_iteration_count(lambdaHistory), ...
    'failureFlag', failureFlag);
end

function outcome = solve_mikota_eigs(Ksparse, Msparse, m, tol, maxIter, v0)
opts = struct('tol', tol, 'maxit', maxIter, 'v0', v0);
solveTimer = tic;
[~, D, flag] = eigs(Ksparse, Msparse, m, 'sm', opts);
solverSeconds = toc(solveTimer);
outcome = struct('eigenvalues', diag(D), 'setupSeconds', 0, ...
    'solverSeconds', solverSeconds, 'iterationCount', NaN, ...
    'failureFlag', double(flag ~= 0));
end

function outcome = solve_lobpcg_standard(initialVectors, operatorA, tol, maxIter)
solveTimer = tic;
[~, values, failureFlag, lambdaHistory] = lobpcg(initialVectors, ...
    operatorA, tol, maxIter, 0);
solverSeconds = toc(solveTimer);
outcome = struct('eigenvalues', values, 'setupSeconds', 0, ...
    'solverSeconds', solverSeconds, ...
    'iterationCount', lobpcg_iteration_count(lambdaHistory), ...
    'failureFlag', failureFlag);
end

function outcome = solve_sakurai_direct_eigs(Ssparse, m, tol, maxIter, v0)
opts = struct('tol', tol, 'maxit', maxIter, 'v0', v0);
solveTimer = tic;
[~, D, flag] = eigs(Ssparse, m, 'sa', opts);
solverSeconds = toc(solveTimer);
outcome = struct('eigenvalues', diag(D), 'setupSeconds', 0, ...
    'solverSeconds', solverSeconds, 'iterationCount', NaN, ...
    'failureFlag', double(flag ~= 0));
end

function outcome = solve_sakurai_inverse_lobpcg(initialVectors, Ssparse, tol, maxIter)
setupTimer = tic;
cholR = chol(Ssparse);
negInvOp = @(x) -(cholR \ (cholR' \ x));
setupSeconds = toc(setupTimer);

solveTimer = tic;
[~, negInvValues, failureFlag, lambdaHistory] = lobpcg(initialVectors, ...
    negInvOp, tol, maxIter, 0);
solverSeconds = toc(solveTimer);

outcome = struct('eigenvalues', 1 ./ (-real(negInvValues(:))), ...
    'setupSeconds', setupSeconds, 'solverSeconds', solverSeconds, ...
    'iterationCount', lobpcg_iteration_count(lambdaHistory), ...
    'failureFlag', failureFlag);
end

function count = lobpcg_iteration_count(lambdaHistory)
% Iterations: the Rayleigh-Ritz steps of the loop, between the initial and
% the postprocessing columns of the history; SciPy's history ends with its
% best iterate, so for SciPy, the steps up to that iterate.
count = size(lambdaHistory, 2) - 2;
end

function available = scipy_lobpcg_available()
% Whether scipy_lobpcg_runner.py runs; reports the SciPy version or the error.
[status, output] = system([scipy_runner_command({'--version'}), ' 2>&1']);
available = status == 0;
if available
    fprintf('SciPy %s lobpcg runs through scipy_lobpcg_runner.py\n', strtrim(output));
else
    fprintf('SciPy lobpcg runs skipped: %s\n', strtrim(output));
end
end

function outcome = solve_scipy_lobpcg(problem, A, B, initialVectors, tol, maxIter)
% scipy.sparse.linalg.lobpcg in a Python subprocess, set up by
% scipy_lobpcg_runner.py as in SciPy's own benchmark. SciPy runs maxiter + 1
% Rayleigh-Ritz steps, so maxiter = maxIter - 1 allows as many steps as
% lobpcg with maxIterations = maxIter. Its histories have the same layout as
% lobpcg's, one row per Rayleigh-Ritz step, so the iteration count is read
% the same way.
inputFile = [tempname, '.mat'];
outputFile = [tempname, '.mat'];
fileCleanup = onCleanup(@() delete_existing_files({inputFile, outputFile}));
X = double(initialVectors); %#ok<NASGU>
maxiter = maxIter - 1; %#ok<NASGU>
if exist('OCTAVE_VERSION', 'builtin')
    save('-v7', inputFile, 'problem', 'A', 'B', 'X', 'tol', 'maxiter');
else
    save(inputFile, 'problem', 'A', 'B', 'X', 'tol', 'maxiter', '-v7');
end
[status, output] = system([scipy_runner_command({inputFile, outputFile}), ' 2>&1']);
if status ~= 0
    error('BLOPEX:benchmark_lobpcg_solvers:ScipyFailed', ...
        'scipy_lobpcg_runner.py failed for %s: %s', problem, strtrim(output));
end
result = load(outputFile);
outcome = struct('eigenvalues', double(result.eigenvalues(:)), ...
    'setupSeconds', double(result.setupSeconds), ...
    'solverSeconds', double(result.solverSeconds), ...
    'iterationCount', lobpcg_iteration_count(result.lambdaHistory.'), ...
    'failureFlag', double(~all(result.residualNormsHistory(end, :) <= tol)));
clear fileCleanup
end

function command = scipy_runner_command(arguments)
% Shell command running scipy_lobpcg_runner.py with ARGUMENTS; the Python
% executable is BLOPEX_PYTHON if set, else python on the system path.
pythonExecutable = getenv('BLOPEX_PYTHON');
if isempty(pythonExecutable)
    pythonExecutable = 'python';
end
runner = fullfile(fileparts(mfilename('fullpath')), 'scipy_lobpcg_runner.py');
parts = [{pythonExecutable, runner}, arguments];
for index = 1:numel(parts)
    if any(parts{index} == ' ')
        parts{index} = ['"', parts{index}, '"'];
    end
end
command = strjoin(parts, ' ');
if ispc && command(1) == '"'
    command = ['"', command, '"'];  % cmd /c removes the outermost quotes
end
end

function delete_existing_files(files)
for index = 1:numel(files)
    if exist(files{index}, 'file') == 2
        delete(files{index});
    end
end
end

function outcome = solve_sakurai_inverse_eigs(Ssparse, n, m, tol, maxIter, v0)
setupTimer = tic;
cholR = chol(Ssparse);
invOp = @(x) cholR \ (cholR' \ x);
setupSeconds = toc(setupTimer);

opts = struct('issym', 1, 'isreal', 1, 'tol', tol, 'maxit', maxIter, 'v0', v0);
solveTimer = tic;
[~, D, flag] = eigs(invOp, n, m, 'la', opts);
solverSeconds = toc(solveTimer);

outcome = struct('eigenvalues', 1 ./ real(diag(D)), ...
    'setupSeconds', setupSeconds, 'solverSeconds', solverSeconds, ...
    'iterationCount', NaN, 'failureFlag', double(flag ~= 0));
end

function outcome = solve_dense_generalized_eig(Kdense, Mdense, m)
solveTimer = tic;
values = sort(real(eig(Kdense, Mdense)));
solverSeconds = toc(solveTimer);
outcome = struct('eigenvalues', values(1:m), 'setupSeconds', 0, ...
    'solverSeconds', solverSeconds, 'iterationCount', NaN, 'failureFlag', 0);
end

function outcome = solve_dense_standard_eig(Sdense, m)
solveTimer = tic;
values = sort(real(eig(Sdense)));
solverSeconds = toc(solveTimer);
outcome = struct('eigenvalues', values(1:m), 'setupSeconds', 0, ...
    'solverSeconds', solverSeconds, 'iterationCount', NaN, 'failureFlag', 0);
end

function [Ksparse, Msparse, Kfun, Mfun, d0, d1, exactValues] = ...
        build_mikota_pair(n, m)
d0 = (2 * n - 1:-2:1)';
d1 = -(n - 1:-1:1)';
mDiag = 1 ./ (1:n)';
Ksparse = spdiags([[d1; 0], d0, [0; d1]], -1:1, n, n);
Msparse = spdiags(mDiag, 0, n, n);
Kfun = @(x) apply_mikota_k(d0, d1, x);
Mfun = @(x) bsxfun(@times, mDiag, x);
exactValues = ((1:m)') .^ 2;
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

function [Ssparse, Sfun, exactValues] = build_sakurai(n, m)
e = ones(n, 1);
d0 = [5; 6 * ones(n - 2, 1); 5];
Ssparse = spdiags([e, -4 * e, d0, -4 * e, e], -2:2, n, n);
Sfun = @(x) apply_sakurai(x);
k = (n + 1 - m:n)';
exactValues = flipud(16 * cos(0.5 * k * pi / (n + 1)) .^ 4);
end

function y = apply_sakurai(x)
n = size(x, 1);
y = zeros(size(x), 'like', x);
y(1, :) = 5 * x(1, :) - 4 * x(2, :) + x(3, :);
y(2, :) = -4 * x(1, :) + 6 * x(2, :) - 4 * x(3, :) + x(4, :);
if n > 4
    y(3:n - 2, :) = x(1:n - 4, :) - 4 * x(2:n - 3, :) + ...
        6 * x(3:n - 2, :) - 4 * x(4:n - 1, :) + x(5:n, :);
end
y(n - 1, :) = x(n - 3, :) - 4 * x(n - 2, :) + 6 * x(n - 1, :) - 4 * x(n, :);
y(n, :) = x(n - 2, :) - 4 * x(n - 1, :) + 5 * x(n, :);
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
    write_solver_reference(currentResults, referencePath);
    reference = jsondecode(fileread(referencePath));
end
diffReport = compare_solver_benchmarks(currentResults, reference);
print_solver_diff(diffReport, referencePath);
write_json_file(diffReport, diffPath);
fprintf('Saved solver benchmark diff: %s\n', diffPath);
end

function write_solver_reference(results, filePath)
reference = struct( ...
    'schemaVersion', 1, ...
    'benchmarkName', 'LOBPCG vs EIGS vs EIG solver benchmark', ...
    'generatedAt', solver_timestamp(), ...
    'runtime', solver_runtime_name(), ...
    'matlabVersion', version, ...
    'cases', {results});
write_json_file(reference, filePath);
fprintf('Saved solver benchmark reference: %s\n', filePath);
end

function diffReport = compare_solver_benchmarks(currentResults, referenceStruct)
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
    'problem', '', 'matrixOrder', 0, 'blockSize', 0, 'seed', NaN, ...
    'solver', '', 'solverTolerance', NaN, 'maxIterations', NaN, ...
    'accuracyTolerance', NaN, 'referenceFound', false, ...
    'totalSecondsDelta', NaN, 'totalSecondsRatio', NaN, ...
    'iterationCountDelta', NaN, 'maxRelativeEigenvalueErrorDelta', NaN, ...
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
        if is_matching_solver_case(current, reference)
            matchIndex = referenceIndex;
            break
        end
    end
    comparisons(currentIndex).problem = current.problem;
    comparisons(currentIndex).matrixOrder = current.matrixOrder;
    comparisons(currentIndex).blockSize = current.blockSize;
    comparisons(currentIndex).seed = current.seed;
    comparisons(currentIndex).solver = current.solver;
    comparisons(currentIndex).solverTolerance = current.solverTolerance;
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
        comparisons(currentIndex).maxRelativeEigenvalueErrorDelta = ...
            current.maxRelativeEigenvalueError - reference.maxRelativeEigenvalueError;
        comparisons(currentIndex).accuracyPassedChanged = ...
            logical(current.accuracyPassed) ~= logical(reference.accuracyPassed);
    end
end

unmatched = find(~referenceMatched);
referenceOnly = repmat(struct('problem', '', 'matrixOrder', 0, ...
    'blockSize', 0, 'seed', NaN, 'solver', '', 'solverTolerance', NaN, ...
    'maxIterations', NaN, 'accuracyTolerance', NaN), 1, numel(unmatched));
for index = 1:numel(unmatched)
    item = referenceCases(unmatched(index));
    referenceOnly(index) = struct( ...
        'problem', item.problem, ...
        'matrixOrder', double(item.matrixOrder), ...
        'blockSize', double(item.blockSize), ...
        'seed', get_optional_numeric_field(item, 'seed'), ...
        'solver', item.solver, ...
        'solverTolerance', get_optional_numeric_field(item, 'solverTolerance'), ...
        'maxIterations', get_optional_numeric_field(item, 'maxIterations'), ...
        'accuracyTolerance', get_optional_numeric_field(item, 'accuracyTolerance'));
end

diffReport = struct( ...
    'schemaVersion', 1, ...
    'generatedAt', solver_timestamp(), ...
    'referenceGeneratedAt', referenceGeneratedAt, ...
    'runtime', solver_runtime_name(), ...
    'matlabVersion', version, ...
    'comparisons', comparisons, ...
    'referenceOnly', referenceOnly);
end

function tf = is_matching_solver_case(current, reference)
tf = false;
requiredFields = {'problem', 'matrixOrder', 'blockSize', 'seed', 'solver', ...
    'solverTolerance', 'maxIterations', 'accuracyTolerance'};
for idx = 1:numel(requiredFields)
    if ~isfield(reference, requiredFields{idx})
        return
    end
end
tf = strcmp(current.problem, reference.problem) && ...
    isequal(double(current.matrixOrder), double(reference.matrixOrder)) && ...
    isequal(double(current.blockSize), double(reference.blockSize)) && ...
    isequal(double(current.seed), double(reference.seed)) && ...
    strcmp(current.solver, reference.solver) && ...
    isequal(double(current.solverTolerance), double(reference.solverTolerance)) && ...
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

function print_solver_diff(report, referencePath)
fprintf('\nSolver benchmark deltas versus %s\n', referencePath);
for index = 1:numel(report.comparisons)
    item = report.comparisons(index);
    fprintf('  %s n=%d %-19s: ', item.problem, item.matrixOrder, item.solver);
    if item.referenceFound
        fprintf('time %+.4f s (%.2fx), rel-err delta %+.2e, gate-changed %d\n', ...
            item.totalSecondsDelta, item.totalSecondsRatio, ...
            item.maxRelativeEigenvalueErrorDelta, item.accuracyPassedChanged);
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
    error('BLOPEX:benchmark_lobpcg_solvers:InvalidJsonPath', ...
        'JSON paths must be character vectors or scalar strings.');
end
end

function filePath = make_diff_path(referencePath)
[folder, name, extension] = fileparts(referencePath);
if isempty(extension)
    extension = '.json';
end
runtimeSuffix = ['_', solver_runtime_tag()];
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
    error('BLOPEX:benchmark_lobpcg_solvers:IdenticalJsonPaths', ...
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

function timestamp = solver_timestamp()
if exist('OCTAVE_VERSION', 'builtin')
    timestamp = datestr(now, 30);
else
    timestamp = char(datetime("now", 'Format', "yyyyMMdd'T'HHmmss"));
end
end

function tag = solver_runtime_tag()
if exist('OCTAVE_VERSION', 'builtin')
    tag = 'octave';
else
    tag = 'matlab';
end
end

function name = solver_runtime_name()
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
