%TEST_LOBPCG_INPUT_FORMATS Check LOBPCG numerical consistency by input format.
%
% Call test_lobpcg_input_formats to solve the constrained generalized problem
%
%     A*x = lambda*B*x,  A = diag(1:n),  B = 2*I,  Y = e_1,
%
% for the two smallest eigenpairs. The constraint excludes the first
% coordinate, so the expected eigenvalues are 1 and 1.5. A diagonal
% preconditioner, T = A^-1, is supplied in every solve.
%
% SERIAL FORMAT COMBINATIONS
% For each of double, single, and complex input values, the script runs:
%   1. Full numeric A, B, initial vectors X, and constraints Y.
%   2. Sparse A only.
%   3. Sparse B only.
%   4. Sparse X only.
%   5. Sparse Y only.
%   6. Sparse A, B, X, and Y together.
%   7. Function-handle A and B with a function-handle preconditioner.
%   8. Character-name A, B, and preconditioner functions.
%
% These eight combinations across three value types produce 24 serial test
% cases, plus 6 mixed-format and mixed-precision cases (sparse/handle
% operator mixes, double/single input mixes, complex A with real B, and
% single-precision complex inputs), plus 5 non-invariant generalized
% constraint cases (non-scalar tridiagonal SPD B, T = A^-1, and 2-column
% non-invariant Y across double full, double all-sparse, function-handle,
% single full, and complex full formats). Function-handle and character-name
% helpers support the same numeric type as the tested inputs.
%
% CODISTRIBUTED COMBINATIONS
% When Parallel Computing Toolbox is installed and licensed, the script
% starts a two-worker local pool if needed and tests double-precision
% codistributed A only, B only, X only, Y only, all four inputs together,
% and an all-codistributed non-invariant generalized constraint problem.
% It closes only a pool that it created.
%
% VALIDATION
% Every result is sorted by eigenvalue and its eigenvector phases are
% normalized before comparison with a full double-precision reference.
% Both serial and codistributed cases require failureFlag == 0, matching
% eigenvalues within comparisonTolerance, and matching eigenvectors plus a
% relative generalized residual norm within
% relativeResidualToleranceFactor * comparisonTolerance (1e-5 for
% double/complex and 5e-2 for single). Unsupported runtime cases (such as
% sparse single matrices in GNU Octave or codistributed arrays without
% Parallel Computing Toolbox) are reported separately as skipped.
%
% The function temporarily prioritizes the parent lobpcg.m on the MATLAB
% path and reports the resolved implementation path. It removes only the
% path entries it adds and leaves caller variables and figures untouched.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   License:  MIT / Apache-2.0
%   Copyright (c) 2026 A.V. Knyazev, Andrew.Knyazev@ucdenver.edu
%   $Revision: 1.0 $  $Date: 1-November-2026
%   Tested in MATLAB Parallel Computing Toolbox 26.2 (R2026b) and GNU Octave 10.2.0
function test_lobpcg_input_formats
parameters = struct('matrixSize', 30, 'blockSize', 2, ...
    'constraintCount', 1, 'generalizedScale', 2, ...
    'maxIterations', 100, 'referenceTolerance', 1e-7, ...
    'doubleResidualTolerance', 1e-8, 'singleResidualTolerance', 1e-4, ...
    'singleComparisonTolerance', 5e-3, 'comparisonTolerance', 1e-6, ...
    'relativeResidualToleranceFactor', 10, 'parallelWorkerCount', 2, ...
    'quietVerbosity', 0, 'expectedGeneralizedValues', [1; 1.5]);

previousRngState = rng;
rngCleanup = onCleanup(@() rng(previousRngState));
rng(1729);

scriptFolder = fileparts(mfilename('fullpath'));
lobpcgFolder = fileparts(scriptFolder);
pathEntries = strsplit(path, pathsep);
addedLobpcgFolder = ~any(strcmp(pathEntries, lobpcgFolder));
if addedLobpcgFolder
    addpath(lobpcgFolder, '-begin');
end
pathCleanup = onCleanup(@() remove_path_if_added(lobpcgFolder, addedLobpcgFolder));
clear lobpcg
rehash;
expectedLobpcgPath = fullfile(lobpcgFolder, 'lobpcg.m');
resolvedLobpcgPath = which('lobpcg');
assert(strcmpi(resolvedLobpcgPath, expectedLobpcgPath), ...
    'MATLAB resolved lobpcg to %s instead of %s.', ...
    resolvedLobpcgPath, expectedLobpcgPath);
fprintf('Using LOBPCG implementation: %s\n', resolvedLobpcgPath);

matrixSize = parameters.matrixSize;
blockSize = parameters.blockSize;
initialReal = randn(matrixSize, blockSize);
initialImaginary = randn(matrixSize, blockSize);
helperPath = create_character_operator_helpers(parameters.generalizedScale);
helperCleanup = onCleanup(@() remove_character_operator_helpers(helperPath));

referenceInputs = make_inputs('double', initialReal, initialImaginary, parameters);
reference = solve_lobpcg(referenceInputs, referenceInputs.operatorA, ...
    referenceInputs.operatorB, referenceInputs.preconditioner);
assert_expected_solution(reference, parameters);

precisionNames = {'double', 'single', 'complex'};
sparseFields = {'operatorA', 'operatorB', 'initialVectors', 'constraints'};
resultsPerPrecision = 1 + numel(sparseFields) + 3;
mixedCaseCount = 6;
nonInvariantCaseCount = 5;
emptyResult = struct('name', '', 'passed', false, 'skipped', false, 'message', '');
results = repmat(emptyResult, 1, ...
    numel(precisionNames) * resultsPerPrecision + mixedCaseCount + ...
    nonInvariantCaseCount + 1);
resultIndex = 0;
for precisionIndex = 1:numel(precisionNames)
    precisionName = precisionNames{precisionIndex};
    inputs = make_inputs(precisionName, initialReal, initialImaginary, parameters);
    comparisonTolerance = tolerance_for(precisionName, parameters);
    isOctaveSingle = strcmp(precisionName, 'single') && ...
        exist('OCTAVE_VERSION', 'builtin') ~= 0;

    resultIndex = resultIndex + 1;
    results(resultIndex) = run_case([precisionName ' full numeric inputs'], ...
        @() assert_consistent(solve_lobpcg(inputs, inputs.operatorA, ...
        inputs.operatorB, inputs.preconditioner), ...
        reference, comparisonTolerance));

    for fieldIndex = 1:numel(sparseFields)
        fieldName = sparseFields{fieldIndex};
        resultIndex = resultIndex + 1;
        if isOctaveSingle
            results(resultIndex) = skip_case(sprintf('%s sparse %s', ...
                precisionName, fieldName), ...
                'Octave does not support sparse single matrices');
        else
            candidate = sparse_input(inputs, fieldName);
            results(resultIndex) = run_case(sprintf('%s sparse %s', ...
                precisionName, fieldName), @() assert_consistent( ...
                solve_lobpcg(candidate, candidate.operatorA, candidate.operatorB, ...
                candidate.preconditioner), reference, comparisonTolerance));
        end
    end

    resultIndex = resultIndex + 1;
    if isOctaveSingle
        results(resultIndex) = skip_case([precisionName ' all sparse numeric inputs'], ...
            'Octave does not support sparse single matrices');
    else
        candidate = sparse_all_numeric_inputs(inputs);
        results(resultIndex) = run_case([precisionName ' all sparse numeric inputs'], ...
            @() assert_consistent(solve_lobpcg(candidate, candidate.operatorA, ...
            candidate.operatorB, candidate.preconditioner), ...
            reference, comparisonTolerance));
    end
    resultIndex = resultIndex + 1;
    results(resultIndex) = run_case([precisionName ' function-handle operators'], ...
        @() assert_consistent(solve_lobpcg(inputs, ...
        @(vectors) inputs.operatorA * vectors, ...
        @(vectors) inputs.operatorB * vectors, inputs.preconditioner), ...
        reference, comparisonTolerance));
    resultIndex = resultIndex + 1;
    results(resultIndex) = run_case([precisionName ' character-name operators'], ...
        @() assert_consistent(solve_lobpcg(inputs, ...
        'lobpcg_format_operator_a', 'lobpcg_format_operator_b', ...
        'lobpcg_format_preconditioner'), ...
        reference, comparisonTolerance));
end

% Mixed representation and mixed-precision combinations.
doubleInputs = referenceInputs;
singleInputs = make_inputs('single', initialReal, initialImaginary, parameters);
complexInputs = make_inputs('complex', initialReal, initialImaginary, parameters);

resultIndex = resultIndex + 1;
results(resultIndex) = run_case('mixed sparse A with function-handle B and T', ...
    @() assert_consistent(solve_lobpcg(doubleInputs, ...
    sparse(doubleInputs.operatorA), ...
    @(vectors) doubleInputs.operatorB * vectors, doubleInputs.preconditioner), ...
    reference, parameters.comparisonTolerance));

resultIndex = resultIndex + 1;
results(resultIndex) = run_case('mixed function-handle A with sparse B and character T', ...
    @() assert_consistent(solve_lobpcg(doubleInputs, ...
    @(vectors) doubleInputs.operatorA * vectors, ...
    sparse(doubleInputs.operatorB), 'lobpcg_format_preconditioner'), ...
    reference, parameters.comparisonTolerance));

mixedSingleX = doubleInputs;
mixedSingleX.initialVectors = singleInputs.initialVectors;
mixedSingleX.residualTolerance = singleInputs.residualTolerance;
mixedSingleX.expectedClass = 'single';
resultIndex = resultIndex + 1;
results(resultIndex) = run_case('mixed double A/B/Y with single X', ...
    @() assert_consistent(solve_lobpcg(mixedSingleX, ...
    mixedSingleX.operatorA, mixedSingleX.operatorB, mixedSingleX.preconditioner), ...
    reference, parameters.singleComparisonTolerance));

mixedSingleA = doubleInputs;
mixedSingleA.operatorA = singleInputs.operatorA;
mixedSingleA.residualTolerance = singleInputs.residualTolerance;
mixedSingleA.expectedClass = 'single';
resultIndex = resultIndex + 1;
results(resultIndex) = run_case('mixed single A with double X/B/Y', ...
    @() assert_consistent(solve_lobpcg(mixedSingleA, ...
    mixedSingleA.operatorA, mixedSingleA.operatorB, mixedSingleA.preconditioner), ...
    reference, parameters.singleComparisonTolerance));

mixedComplexRealB = complexInputs;
mixedComplexRealB.operatorB = doubleInputs.operatorB;
resultIndex = resultIndex + 1;
results(resultIndex) = run_case('mixed complex A/X/Y with real B', ...
    @() assert_consistent(solve_lobpcg(mixedComplexRealB, ...
    mixedComplexRealB.operatorA, mixedComplexRealB.operatorB, ...
    mixedComplexRealB.preconditioner), reference, parameters.comparisonTolerance));

singleComplexInputs = complexInputs;
singleComplexInputs.operatorA = single(complexInputs.operatorA);
singleComplexInputs.operatorB = single(complexInputs.operatorB);
singleComplexInputs.initialVectors = single(complexInputs.initialVectors);
singleComplexInputs.constraints = single(complexInputs.constraints);
singleComplexInputs.diagonal = single(complexInputs.diagonal);
singleComplexInputs.residualTolerance = singleInputs.residualTolerance;
singleComplexInputs.expectedClass = 'single';
resultIndex = resultIndex + 1;
results(resultIndex) = run_case('single complex full numeric inputs', ...
    @() assert_consistent(solve_lobpcg(singleComplexInputs, ...
    singleComplexInputs.operatorA, singleComplexInputs.operatorB, ...
    singleComplexInputs.preconditioner), ...
    reference, parameters.singleComparisonTolerance));

% Non-invariant generalized constraint combinations (non-scalar SPD B, T = A^-1).
nonInvDouble = make_non_invariant_inputs('double', initialReal, ...
    initialImaginary, parameters);
nonInvReference = solve_lobpcg(nonInvDouble, nonInvDouble.operatorA, ...
    nonInvDouble.operatorB, nonInvDouble.preconditioner);
assert_expected_non_invariant_solution(nonInvReference, nonInvDouble, parameters);

resultIndex = resultIndex + 1;
results(resultIndex) = run_case('non-invariant generalized double full inputs', ...
    @() assert_consistent(solve_lobpcg(nonInvDouble, nonInvDouble.operatorA, ...
    nonInvDouble.operatorB, nonInvDouble.preconditioner), ...
    nonInvReference, parameters.comparisonTolerance));

nonInvSparse = sparse_all_numeric_inputs(nonInvDouble);
resultIndex = resultIndex + 1;
results(resultIndex) = run_case('non-invariant generalized double all sparse inputs', ...
    @() assert_consistent(solve_lobpcg(nonInvSparse, nonInvSparse.operatorA, ...
    nonInvSparse.operatorB, nonInvSparse.preconditioner), ...
    nonInvReference, parameters.comparisonTolerance));

resultIndex = resultIndex + 1;
results(resultIndex) = run_case('non-invariant generalized function-handle operators', ...
    @() assert_consistent(solve_lobpcg(nonInvDouble, ...
    @(vectors) nonInvDouble.operatorA * vectors, ...
    @(vectors) nonInvDouble.operatorB * vectors, nonInvDouble.preconditioner), ...
    nonInvReference, parameters.comparisonTolerance));

nonInvSingle = make_non_invariant_inputs('single', initialReal, ...
    initialImaginary, parameters);
resultIndex = resultIndex + 1;
results(resultIndex) = run_case('non-invariant generalized single full inputs', ...
    @() assert_consistent(solve_lobpcg(nonInvSingle, nonInvSingle.operatorA, ...
    nonInvSingle.operatorB, nonInvSingle.preconditioner), ...
    nonInvReference, parameters.singleComparisonTolerance));

nonInvComplex = make_non_invariant_inputs('complex', initialReal, ...
    initialImaginary, parameters);
resultIndex = resultIndex + 1;
results(resultIndex) = run_case('non-invariant generalized complex full inputs', ...
    @() assert_consistent(solve_lobpcg(nonInvComplex, nonInvComplex.operatorA, ...
    nonInvComplex.operatorB, nonInvComplex.preconditioner), ...
    nonInvReference, parameters.comparisonTolerance));

resultIndex = resultIndex + 1;
if has_parallel_support()
    results(resultIndex) = run_case('codistributed matrix and vector inputs', ...
        @() verify_codistributed_inputs(referenceInputs, reference, ...
        nonInvDouble, nonInvReference));
else
    results(resultIndex) = skip_case('codistributed matrix and vector inputs', ...
        'Parallel Computing Toolbox is unavailable');
end

passed = sum([results.passed]);
skipped = sum([results.skipped]);
failedMask = ~[results.passed] & ~[results.skipped];
failed = sum(failedMask);
fprintf('\nLOBPCG input-format consistency suite: %d passed, %d skipped, %d failed.\n', ...
    passed, skipped, failed);
for result = results(failedMask)
    fprintf('  FAIL: %s\n%s\n', result.name, result.message);
end
clear helperCleanup pathCleanup rngCleanup
assert(failed == 0 && (passed + skipped) == numel(results), ...
    'LOBPCG input-format consistency suite failed.');
end

function result = run_case(name, testFunction)
    result = struct('name', name, 'passed', false, 'skipped', false, 'message', '');
    try
        testFunction();
        result.passed = true;
        fprintf('PASS: %s\n', name);
    catch exception
        if isa(exception, 'MException')
            result.message = getReport(exception, 'extended', 'hyperlinks', 'off');
        else
            result.message = exception.message;
        end
        fprintf('FAIL: %s\n', name);
    end
end

function result = skip_case(name, reason)
    result = struct('name', name, 'passed', false, 'skipped', true, 'message', reason);
    fprintf('SKIP: %s (%s)\n', name, reason);
end

function inputs = make_inputs(precisionName, initialReal, initialImaginary, parameters)
    matrixSize = size(initialReal, 1);
    diagonal = (1:matrixSize)';
    switch precisionName
        case 'double'
            inputs.operatorA = diag(diagonal);
            inputs.operatorB = parameters.generalizedScale * eye(matrixSize);
            inputs.initialVectors = initialReal;
            inputs.constraints = eye(matrixSize, parameters.constraintCount);
            inputs.diagonal = diagonal;
            inputs.residualTolerance = parameters.doubleResidualTolerance;
        case 'single'
            inputs.operatorA = single(diag(diagonal));
            inputs.operatorB = single(parameters.generalizedScale * eye(matrixSize));
            inputs.initialVectors = single(initialReal);
            inputs.constraints = single(eye(matrixSize, parameters.constraintCount));
            inputs.diagonal = single(diagonal);
            inputs.residualTolerance = single(parameters.singleResidualTolerance);
        case 'complex'
            inputs.operatorA = complex(diag(diagonal));
            inputs.operatorB = complex(parameters.generalizedScale * eye(matrixSize));
            inputs.initialVectors = complex(initialReal, initialImaginary);
            inputs.constraints = complex(eye(matrixSize, parameters.constraintCount));
            inputs.diagonal = complex(diagonal);
            inputs.residualTolerance = parameters.doubleResidualTolerance;
        otherwise
            error('LOBPCG:test:UnknownPrecision', ...
                'Unknown precision %s.', precisionName);
    end
    inputs.preconditioner = @format_preconditioner;
    inputs.maxIterations = parameters.maxIterations;
    inputs.expectedClass = class(inputs.initialVectors);
    inputs.expectsComplex = strcmp(precisionName, 'complex');
    inputs.comparisonTolerance = tolerance_for(precisionName, parameters);
    inputs.relativeResidualToleranceFactor = parameters.relativeResidualToleranceFactor;
    inputs.quietVerbosity = parameters.quietVerbosity;
    inputs.parallelWorkerCount = parameters.parallelWorkerCount;
end

function candidate = sparse_input(inputs, fieldName)
    candidate = inputs;
    candidate.(fieldName) = sparse(candidate.(fieldName));
end

function candidate = sparse_all_numeric_inputs(inputs)
    candidate = inputs;
    candidate.operatorA = sparse(candidate.operatorA);
    candidate.operatorB = sparse(candidate.operatorB);
    candidate.initialVectors = sparse(candidate.initialVectors);
    candidate.constraints = sparse(candidate.constraints);
end

function result = solve_lobpcg(inputs, operatorA, operatorB, operatorT)
    if isnumeric(operatorB) || isa(operatorB, 'codistributed')
        % Numeric B is followed by constraints, then the preconditioner handle.
        [vectors, values, failureFlag] = lobpcg(inputs.initialVectors, ...
            operatorA, operatorB, inputs.constraints, operatorT, ...
            inputs.residualTolerance, inputs.maxIterations, inputs.quietVerbosity);
    else
        % Function/name B and T are parsed before the constraint matrix.
        [vectors, values, failureFlag] = lobpcg(inputs.initialVectors, ...
            operatorA, operatorB, operatorT, inputs.constraints, ...
            inputs.residualTolerance, inputs.maxIterations, inputs.quietVerbosity);
    end
    result = normalize_result(vectors, values, failureFlag, inputs);
end

function result = normalize_result(vectors, values, failureFlag, inputs)
    values = mygather(values);
    vectors = mygather(vectors);
    expectedVectorSize = size(inputs.initialVectors);
    assert(isequal(size(vectors), expectedVectorSize), ...
        'Expected eigenvector size %s, got %s.', ...
        mat2str(expectedVectorSize), mat2str(size(vectors)));
    assert(numel(values) == expectedVectorSize(2), ...
        'Expected %d eigenvalues, got %d.', expectedVectorSize(2), numel(values));
    assert(isnumeric(vectors) && isnumeric(values));
    assert(strcmp(class(vectors), inputs.expectedClass));
    assert(strcmp(class(values), inputs.expectedClass));
    assert(isreal(vectors) ~= inputs.expectsComplex, ...
        'Eigenvector real/complex type did not match the input format.');
    imaginaryTolerance = 100 * eps(class(values)) * max(1, norm(values, 'fro'));
    assert(max(abs(imag(values))) <= imaginaryTolerance, ...
        'Eigenvalues have non-negligible imaginary parts (max %.3e).', ...
        max(abs(imag(values))));
    values = real(values);
    [values, order] = sort(values);
    vectors = vectors(:, order);
    for vectorIndex = 1:size(vectors, 2)
        [largestEntry, pivot] = max(abs(vectors(:, vectorIndex)));
        assert(largestEntry > 0, 'An eigenvector is unexpectedly zero.');
        if isreal(vectors)
            if vectors(pivot, vectorIndex) < 0
                vectors(:, vectorIndex) = -vectors(:, vectorIndex);
            end
        else
            vectors(:, vectorIndex) = vectors(:, vectorIndex) * ...
                exp(-1i * angle(vectors(pivot, vectorIndex)));
        end
    end
    operatorA = mygather(inputs.operatorA);
    operatorB = mygather(inputs.operatorB);
    constraints = mygather(inputs.constraints);
    operatorAVectors = operatorA * vectors;
    operatorBVectors = operatorB * vectors;
    % bsxfun preserves compatibility with MATLAB releases before implicit expansion.
    scaledOperatorBVectors = bsxfun(@times, operatorBVectors, values');
    residuals = operatorAVectors - scaledOperatorBVectors;
    if ~isempty(constraints)
        operatorBConstraints = double(operatorB) * double(constraints);
        [orthoBasis, ~] = qr(operatorBConstraints, 0);
        residualsDouble = double(residuals);
        for pass = 1:2
            residualsDouble = residualsDouble - ...
                orthoBasis * (orthoBasis' * residualsDouble);
        end
        residuals = residualsDouble;
        normConstraints = bsxfun(@rdivide, double(constraints), ...
            sqrt(sum(abs(double(constraints)).^2, 1)));
        constraintLeak = norm(normConstraints' * double(operatorBVectors), 'fro');
        constraintLimit = inputs.relativeResidualToleranceFactor * ...
            inputs.comparisonTolerance;
        assert(constraintLeak <= constraintLimit, ...
            'Constraint violation ||Y''*B*X||_F = %.3e exceeds %.3e.', ...
            constraintLeak, constraintLimit);
    end
    residualScale = max([norm(double(operatorAVectors), 'fro'), ...
        norm(double(scaledOperatorBVectors), 'fro'), eps(class(values))]);
    relativeResidualNorm = norm(double(residuals), 'fro') / residualScale;
    result = struct('vectors', double(vectors), 'values', double(values), ...
        'failureFlag', failureFlag, ...
        'relativeResidualNorm', double(relativeResidualNorm), ...
        'relativeResidualToleranceFactor', ...
        inputs.relativeResidualToleranceFactor);
end

function inputs = make_non_invariant_inputs(precisionName, initialReal, ...
        initialImaginary, parameters)
    matrixSize = size(initialReal, 1);
    diagonal = (1:matrixSize)';
    offDiag = 0.15 * ones(matrixSize - 1, 1);
    baseA = diag(diagonal);
    baseB = diag(1 + diagonal / matrixSize) + diag(offDiag, 1) + diag(offDiag, -1);
    baseY = [ones(matrixSize, 1), linspace(-1, 1, matrixSize)'];
    switch precisionName
        case 'double'
            inputs.operatorA = baseA;
            inputs.operatorB = baseB;
            inputs.initialVectors = initialReal;
            inputs.constraints = baseY;
            inputs.diagonal = diagonal;
            inputs.residualTolerance = parameters.doubleResidualTolerance;
        case 'single'
            inputs.operatorA = single(baseA);
            inputs.operatorB = single(baseB);
            inputs.initialVectors = single(initialReal);
            inputs.constraints = single(baseY);
            inputs.diagonal = single(diagonal);
            inputs.residualTolerance = single(parameters.singleResidualTolerance);
        case 'complex'
            inputs.operatorA = complex(baseA);
            inputs.operatorB = complex(baseB);
            inputs.initialVectors = complex(initialReal, initialImaginary);
            inputs.constraints = complex(baseY);
            inputs.diagonal = complex(diagonal);
            inputs.residualTolerance = parameters.doubleResidualTolerance;
        otherwise
            error('LOBPCG:test:UnknownPrecision', ...
                'Unknown precision %s.', precisionName);
    end
    inputs.preconditioner = @format_preconditioner;
    inputs.maxIterations = parameters.maxIterations;
    inputs.expectedClass = class(inputs.initialVectors);
    inputs.expectsComplex = strcmp(precisionName, 'complex');
    inputs.comparisonTolerance = tolerance_for(precisionName, parameters);
    inputs.relativeResidualToleranceFactor = parameters.relativeResidualToleranceFactor;
    inputs.quietVerbosity = parameters.quietVerbosity;
    inputs.parallelWorkerCount = parameters.parallelWorkerCount;
end

function assert_expected_non_invariant_solution(result, inputs, parameters)
    assert(result.failureFlag == 0, ...
        'Non-invariant generalized reference problem did not converge.');
    nullBasis = null((inputs.operatorB * inputs.constraints)');
    exactValues = sort(real(eig( ...
        nullBasis' * inputs.operatorA * nullBasis, ...
        nullBasis' * inputs.operatorB * nullBasis)));
    expectedValues = exactValues(1:parameters.blockSize);
    assert_close(result.values, expectedValues, parameters.referenceTolerance);
end

function value = mygather(value)
    if exist('gather', 'file') == 2 || exist('gather', 'builtin') == 5
        value = gather(value);
    end
end

function assert_expected_solution(result, parameters)
    assert(result.failureFlag == 0, 'Reference problem did not converge.');
    assert_close(result.values, parameters.expectedGeneralizedValues, ...
        parameters.referenceTolerance);
end

function assert_consistent(result, reference, tolerance)
    assert(result.failureFlag == 0, 'The format-specific problem did not converge.');
    assert_numerically_consistent(result, reference, tolerance);
end

function assert_numerically_consistent(result, reference, tolerance)
    assert(isequal(size(result.values), size(reference.values)), ...
        'Eigenvalue vector sizes differ.');
    assert(isequal(size(result.vectors), size(reference.vectors)), ...
        'Eigenvector matrix sizes differ.');
    assert_relative_close(result.values, reference.values, tolerance);
    residualLimit = reference.relativeResidualToleranceFactor * tolerance;
    assert_relative_close(result.vectors, reference.vectors, residualLimit);
    assert(result.relativeResidualNorm <= residualLimit, ...
        'Relative generalized residual norm %.3e exceeds %.3e.', ...
        result.relativeResidualNorm, residualLimit);
end

function verify_codistributed_inputs(referenceInputs, reference, ...
        nonInvInputs, nonInvReference)
    if ~has_parallel_support()
        fprintf('SKIP: Parallel Computing Toolbox is unavailable.\n');
        return
    end

    pool = gcp('nocreate');
    createdPool = isempty(pool);
    if createdPool
        pool = parpool('local', referenceInputs.parallelWorkerCount);
    end
    poolCleanup = onCleanup(@() stop_created_pool(pool, createdPool));

    distributedFields = {'operatorA', 'operatorB', 'initialVectors', 'constraints'};
    for fieldIndex = 1:numel(distributedFields)
        fieldName = distributedFields{fieldIndex};
        candidate = referenceInputs;
        candidate.(fieldName) = codistributed(candidate.(fieldName));
        result = solve_lobpcg(candidate, candidate.operatorA, ...
            candidate.operatorB, candidate.preconditioner);
        print_codistributed_result(fieldName, result);
        assert(result.failureFlag == 0, ...
            'Codistributed %s input failed to converge.', fieldName);
        assert_numerically_consistent(result, reference, ...
            referenceInputs.comparisonTolerance);
    end

    candidate = referenceInputs;
    candidate.operatorA = codistributed(candidate.operatorA);
    candidate.operatorB = codistributed(candidate.operatorB);
    candidate.initialVectors = codistributed(candidate.initialVectors);
    candidate.constraints = codistributed(candidate.constraints);
    result = solve_lobpcg(candidate, candidate.operatorA, ...
        candidate.operatorB, candidate.preconditioner);
    print_codistributed_result('all inputs', result);
    assert(result.failureFlag == 0, ...
        'All-codistributed inputs failed to converge.');
    assert_numerically_consistent(result, reference, ...
        referenceInputs.comparisonTolerance);

    nonInvCandidate = nonInvInputs;
    nonInvCandidate.operatorA = codistributed(nonInvCandidate.operatorA);
    nonInvCandidate.operatorB = codistributed(nonInvCandidate.operatorB);
    nonInvCandidate.initialVectors = codistributed(nonInvCandidate.initialVectors);
    nonInvCandidate.constraints = codistributed(nonInvCandidate.constraints);
    nonInvResult = solve_lobpcg(nonInvCandidate, nonInvCandidate.operatorA, ...
        nonInvCandidate.operatorB, nonInvCandidate.preconditioner);
    print_codistributed_result('non-invariant all inputs', nonInvResult);
    assert(nonInvResult.failureFlag == 0, ...
        'All-codistributed non-invariant inputs failed to converge.');
    assert_numerically_consistent(nonInvResult, nonInvReference, ...
        nonInvInputs.comparisonTolerance);
    clear poolCleanup
end

function print_codistributed_result(label, result)
    fprintf('Codistributed %s: flag %d, eigenvalues %s, relative residual %.3e\n', ...
        label, result.failureFlag, mat2str(result.values(:).', 8), ...
        result.relativeResidualNorm);
end

function output = format_preconditioner(input)
    diagonal = (1:size(input, 1))';
    if isa(input, 'codistributed')
        diagonal = codistributed(diagonal);
    else
        diagonal = cast(diagonal, 'like', input);
    end
    output = bsxfun(@rdivide, input, diagonal);
end

function available = has_parallel_support
    available = exist('OCTAVE_VERSION', 'builtin') == 0 && ...
        license('test', 'Distrib_Computing_Toolbox') && ...
        exist('codistributed', 'class') == 8;
end

function stop_created_pool(pool, createdPool)
    if createdPool && ~isempty(pool) && isvalid(pool)
        delete(pool);
    end
end

function helperPath = create_character_operator_helpers(generalizedScale)
    helperPath = tempname;
    assert(mkdir(helperPath), 'Unable to create temporary helper directory.');
    write_helper(fullfile(helperPath, 'lobpcg_format_operator_a.m'), sprintf([ ...
        'function output = lobpcg_format_operator_a(input)\n', ...
        'diagonal = cast((1:size(input, 1))'', ''like'', input);\n', ...
        'output = bsxfun(@times, diagonal, input);\n', ...
        'end\n']));
    write_helper(fullfile(helperPath, 'lobpcg_format_operator_b.m'), sprintf([ ...
        'function output = lobpcg_format_operator_b(input)\n', ...
        'output = %.17g * input;\n', ...
        'end\n'], generalizedScale));
    write_helper(fullfile(helperPath, 'lobpcg_format_preconditioner.m'), sprintf([ ...
        'function output = lobpcg_format_preconditioner(input)\n', ...
        'diagonal = cast((1:size(input, 1))'', ''like'', input);\n', ...
        'output = bsxfun(@rdivide, input, diagonal);\n', ...
        'end\n']));
    addpath(helperPath);
end

function write_helper(fileName, source)
    fileId = fopen(fileName, 'w');
    assert(fileId ~= -1, 'Unable to create %s.', fileName);
    cleanup = onCleanup(@() fclose(fileId));
    fprintf(fileId, '%s', source);
    clear cleanup
end

function remove_character_operator_helpers(helperPath)
    if exist(helperPath, 'dir')
        rmpath(helperPath);
        rmdir(helperPath, 's');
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

function tolerance = tolerance_for(precisionName, parameters)
    if strcmp(precisionName, 'single')
        tolerance = parameters.singleComparisonTolerance;
    else
        tolerance = parameters.comparisonTolerance;
    end
end

function assert_close(actual, expected, tolerance)
    difference = norm(actual - expected, 'fro');
    assert(difference <= tolerance, ...
        'Expected difference <= %.3e, got %.3e.', tolerance, difference);
end

function assert_relative_close(actual, expected, relativeTolerance)
    assert(isequal(size(actual), size(expected)), ...
        'Size mismatch: actual is %s; expected is %s.', ...
        mat2str(size(actual)), mat2str(size(expected)));
    referenceScale = max(norm(expected, 'fro'), eps(class(expected)));
    relativeDifference = norm(actual - expected, 'fro') / referenceScale;
    assert(relativeDifference <= relativeTolerance, ...
        'Expected relative difference <= %.3e, got %.3e.', ...
        relativeTolerance, relativeDifference);
end
