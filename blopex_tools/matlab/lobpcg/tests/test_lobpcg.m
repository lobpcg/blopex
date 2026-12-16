%TEST_LOBPCG Exercise the reachable public branches of ../lobpcg.m.
%
% Run test_lobpcg() from the tests folder (or add tests/ to the path). It
% temporarily prioritizes the parent lobpcg/ folder on the path, uses core
% MATLAB/Octave functionality, and raises an error when any test fails.
% Tested in MATLAB Version: 26.2.0.3386108 (R2026b) and GNU Octave 10.2.0
function test_lobpcg
    C = struct('matrixSize', 30, 'blockSize', 2, ...
        'standardTolerance', 1e-8, 'standardMaxIterations', 80, ...
        'quiet', 0, 'smallMatrixSize', 5, 'fatVectorRows', 6, ...
        'fatVectorColumns', 7, ...
        'smallProblemSize', 20, 'smallProblemBlockSize', 5, ...
        'shortMaxIterations', 1, 'immediateMaxIterations', 5, ...
        'complexTolerance', 1e-6, 'complexMaxIterations', 120, ...
        'singleTolerance', 1e-4, 'singleValueTolerance', 2e-3, ...
        'strictTolerance', 1e-14, 'constraintTolerance', 1e-8, ...
        'warningTolerance', 1e-5, 'residualRankMaxIterations', 5, ...
        'defaultMaxIterations', 20, 'nearExactPerturbation', 1e-12, ...
        'realEigenvalueTolerance', 1e-10, 'valueComparisonTolerance', 1e-6, ...
        'historyTolerance', 1e-12, 'smallestEigenvalues', [1; 2], ...
        'smallestGeneralizedEigenvalues', [0.5; 1], ...
        'constrainedEigenvalues', [2; 3], ...
        'constrainedGeneralizedEigenvalues', [1; 1.5]);
    previousRngState = rng;
    rngCleanup = onCleanup(@() rng(previousRngState));
    rng(42);
    originalPath = path;
    lobpcgFolder = fileparts(fileparts(mfilename('fullpath')));
    helperPath = create_character_operator_helpers();
    helperCleanup = onCleanup(@() restore_test_environment(helperPath, originalPath));
    addpath(lobpcgFolder, '-begin');
    rehash;
    expectedLobpcgPath = fullfile(lobpcgFolder, 'lobpcg.m');
    resolvedLobpcgPath = which('lobpcg');
    assert(strcmpi(resolvedLobpcgPath, expectedLobpcgPath), ...
        'Expected lobpcg at %s but runtime resolved it to %s.', ...
        expectedLobpcgPath, resolvedLobpcgPath);
    
    results = [ ...
        run_case('requires two inputs', @test_missing_inputs), ...
        run_case('requires numeric initial vectors', @test_non_numeric_vectors), ...
        run_case('rejects fat initial vectors', @test_fat_vectors), ...
        run_case('rejects small matrices', @test_small_matrix), ...
        run_case('rejects undersized block problems', @test_small_block_problem), ...
        run_case('rejects constraints that leave too few degrees of freedom', @test_constraints_leave_problem_too_small), ...
        run_case('rejects duplicate matrix inputs', @test_duplicate_matrix_input), ...
        run_case('rejects duplicate constraints', @test_duplicate_constraints), ...
        run_case('rejects unrecognized inputs', @test_unrecognized_input), ...
        run_case('rejects ambiguous empty inputs', @test_unrecognized_empty_input), ...
        run_case('rejects rank-deficient constrained input', @test_constraints_too_tight), ...
        run_case('rejects rank-deficient generalized constrained input', @test_generalized_constraints_too_tight), ...
        run_case('rejects non-positive-definite B', @test_non_positive_definite_b), ...
        run_case('rejects invalid operator dimensions and names', @test_invalid_operator_inputs), ...
        run_case('warns for excess inputs', @test_too_many_inputs_warning), ...
        run_case('warns for excess scalars', @test_too_many_scalars_warning), ...
        run_case('warns for excess function handles', @test_too_many_handles_warning), ...
        run_case('uses default scalar parameters', @test_default_parameters), ...
        run_case('reports every supported operator form', @test_verbosity_reporting), ...
        run_case('solves dense standard problem', @test_dense_standard_problem), ...
        run_case('solves sparse standard problem', @test_sparse_standard_problem), ...
        run_case('solves function-handle A problem', @test_function_handle_a), ...
        run_case('solves character-name A problem', @test_character_name_a), ...
        run_case('solves generalized numeric B problem', @test_numeric_b), ...
        run_case('solves generalized function-handle B problem', @test_function_handle_b), ...
        run_case('solves generalized character-name B problem', @test_character_name_b), ...
        run_case('applies function-handle preconditioner', @test_handle_preconditioner), ...
        run_case('applies character-name preconditioner', @test_character_preconditioner), ...
        run_case('enforces standard constraints', @test_standard_constraints), ...
        run_case('enforces non-invariant standard constraints', @test_non_invariant_standard_constraints), ...
        run_case('enforces generalized constraints', @test_generalized_constraints), ...
        run_case('enforces non-invariant generalized constraints', @test_non_invariant_generalized_constraints), ...
        run_case('verifies final residual norms meet tolerance', @test_final_residual_norms), ...
        run_case('supports complex Hermitian inputs', @test_complex_problem), ...
        run_case('supports single-precision inputs', @test_single_precision_problem), ...
        run_case('freezes converged eigenpairs', @test_partial_convergence), ...
        run_case('detects immediate convergence', @test_immediate_convergence), ...
        run_case('reports incomplete convergence', @test_incomplete_convergence), ...
        run_case('tracks initial and final history endpoints', @test_history_endpoints), ...
        run_case('warns for rank-deficient residuals', @test_rank_deficient_residual), ...
        run_case('uses explicit Gram matrices near convergence', @test_explicit_gram_path), ...
        run_case('returns histories and produces diagnostics', @test_histories_and_diagnostics), ...
        run_case('reports sparse-constraint mismatch', @test_sparsity_warning), ...
        run_case('solves degenerate identity regression cases', @test_identity_regression), ...
        run_case('solves ElasticRod generalized FEM problem', @test_elastic_rod), ...
        run_case('computes Fiedler vector and largest eigenpairs via negation', @test_fiedler_and_largest_via_negation), ...
        run_case('solves generalized complex Hermitian and single-complex problems', @test_hermitian_generalized_and_mixed), ...
        run_case('meets tight single-precision tolerance on negative spectrum', @test_tolerance_single_negative), ...
        run_case('supports mixed double/single operators and preconditioners', @test_mixed_precision_single_operator_and_preconditioner), ...
        run_case('solves MikotaPair with matrix-free operators and single-precision preconditioner', @test_mikota_pair), ...
        run_case('solves direct and inverse Sakurai ill-conditioned problems', @test_sakurai_direct_and_inverse), ...
        run_case('exits gracefully on low-rank PSD and nonsymmetric matrices', @test_low_rank_and_nonsymmetric_graceful_exit), ...
        run_case('matches exact history lengths for maxIterations caps', @test_max_iterations_history_lengths), ...
        run_case('handles badly scaled initial vector columns', @test_badly_scaled_initial_vectors), ...
        run_case('survives ill-conditioned Gram matrix on restart', @test_ill_conditioned_gram_on_restart)];
    
    passed = sum([results.passed]);
    fprintf('\nLOBPCG test suite: %d passed, %d failed.\n', ...
        passed, numel(results) - passed);
    for result = results(~[results.passed])
        fprintf('  FAIL: %s\n%s\n', result.name, result.message);
    end
    
    assert(passed == numel(results), 'LOBPCG test suite failed.');
    fprintf(['Note: the duplicate matrix-size parser condition has been removed. ', ...
        'The hard-coded SYMMETRIC_CONSTRAINTS branch is not externally ', ...
        'reachable. Distributed-array branches require Parallel Computing ', ...
        'Toolbox; the gather fallback requires pre-R2016a MATLAB.\n']);
    clear helperCleanup rngCleanup

function helperPath = create_character_operator_helpers
    helperPath = tempname;
    assert(mkdir(helperPath), 'Unable to create temporary helper directory.');
    write_helper(fullfile(helperPath, 'lobpcg_test_operator.m'), ...
        sprintf(['function output = lobpcg_test_operator(input)\n', ...
         'output = diag(1:size(input, 1)) * input;\n', ...
         'end\n']));
    write_helper(fullfile(helperPath, 'lobpcg_test_b_operator.m'), ...
        sprintf(['function output = lobpcg_test_b_operator(input)\n', ...
         'output = 2 * input;\n', ...
         'end\n']));
    write_helper(fullfile(helperPath, 'lobpcg_test_preconditioner.m'), ...
        sprintf(['function output = lobpcg_test_preconditioner(input)\n', ...
         'output = diag(1:size(input, 1)) \\ input;\n', ...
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

function restore_test_environment(helperPath, originalPath)
    path(originalPath);
    if exist(helperPath, 'dir')
        rmdir(helperPath, 's');
    end
end

function result = run_case(name, test_function)
    result = struct('name', name, 'passed', false, 'message', '');
    try
        test_function();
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

function test_missing_inputs
    [initialVectors, ~] = makeProblemData();
    expect_error(@() lobpcg(), 'BLOPEX:lobpcg:NotEnoughInputs');
    expect_error(@() lobpcg(initialVectors), 'BLOPEX:lobpcg:NotEnoughInputs');
end

function test_non_numeric_vectors
    [~, operatorA] = makeProblemData();
    logicalVectors = true(size(operatorA, 1), 2);
    expect_error(@() lobpcg('invalid', operatorA), ...
        'BLOPEX:lobpcg:FirstInputNotNumeric');
    expect_error(@() lobpcg(logicalVectors, operatorA), ...
        'BLOPEX:lobpcg:FirstInputNotNumeric');
    expect_error(@() lobpcg({1, 2}, operatorA), ...
        'BLOPEX:lobpcg:FirstInputNotNumeric');
end

function test_fat_vectors
    rows = C.fatVectorRows;
    columns = C.fatVectorColumns;
    expect_error(@() lobpcg(randn(rows, columns), eye(rows)), ...
        'BLOPEX:lobpcg:FirstInputFat');
end

function test_small_matrix
    matrixSize = C.smallMatrixSize;
    expect_error(@() lobpcg(randn(matrixSize, 1), eye(matrixSize)), ...
        'BLOPEX:lobpcg:MatrixTooSmall');
end

function test_small_block_problem
    problemSize = C.smallProblemSize;
    problemBlockSize = C.smallProblemBlockSize;
    expect_error(@() lobpcg(randn(problemSize, problemBlockSize), ...
        diag(1:problemSize)), ...
        'BLOPEX:lobpcg:MatrixTooSmall');
end

function test_constraints_leave_problem_too_small
    problemSize = C.smallProblemSize;
    blockSize = 3;
    constraintCount = 6;
    basis = eye(problemSize, blockSize + constraintCount);
    initialVectors = basis(:, 1:blockSize);
    constraints = basis(:, blockSize + 1:end);
    operatorA = diag(1:problemSize);
    expect_error(@() lobpcg(initialVectors, operatorA, constraints), ...
        'BLOPEX:lobpcg:MatrixTooSmall');
end

function test_duplicate_matrix_input
    [initialVectors, operatorA] = makeProblemData();
    identityMatrix = eye(C.matrixSize);
    expect_error(@() lobpcg(initialVectors, operatorA, ...
        identityMatrix, identityMatrix), ...
        'BLOPEX:lobpcg:TooManyMatrixInputs');
end

function test_duplicate_constraints
    [initialVectors, operatorA] = makeProblemData();
    constraints = eye(C.matrixSize, 1);
    expect_error(@() lobpcg(initialVectors, operatorA, constraints, constraints), ...
        'BLOPEX:lobpcg:WrongConstraintsFormat');
end

function test_unrecognized_input
    [initialVectors, operatorA] = makeProblemData();
    badInput = ones(C.blockSize, C.blockSize + 1);
    expect_error(@() lobpcg(initialVectors, operatorA, badInput), ...
        'BLOPEX:lobpcg:UnrecognizedInput');
end

function test_unrecognized_empty_input
    [initialVectors, operatorA] = makeProblemData();
    operatorB = eye(C.matrixSize);
    constraints = eye(C.matrixSize, 1);
    expect_error(@() lobpcg(initialVectors, operatorA, operatorB, ...
        constraints, []), ...
        'BLOPEX:lobpcg:UnrecognizedEmptyInput');
end

function test_constraints_too_tight
    [initialVectors, operatorA] = makeProblemData();
    firstVector = initialVectors(:, 1);
    expect_error(@() lobpcg(firstVector, operatorA, firstVector), ...
        'BLOPEX:lobpcg:ConstraintsTooTight');
end

function test_generalized_constraints_too_tight
    [initialVectors, operatorA] = makeProblemData();
    firstVector = initialVectors(:, 1);
    operatorB = 2 * eye(C.matrixSize);
    expect_error(@() lobpcg(firstVector, operatorA, operatorB, firstVector), ...
        'BLOPEX:lobpcg:InitialNotFullRank');
end

function test_non_positive_definite_b
    [initialVectors, operatorA] = makeProblemData();
    negativeB = -eye(C.matrixSize);
    expect_error(@() lobpcg(initialVectors, operatorA, negativeB), ...
        'BLOPEX:lobpcg:InitialNotFullRank');
end

function test_invalid_operator_inputs
    [initialVectors, operatorA] = makeProblemData();
    wrongSizeA = eye(C.matrixSize + 1);
    expect_any_error(@() lobpcg(initialVectors, wrongSizeA));
    expect_any_error(@() lobpcg(initialVectors, 'lobpcg_missing_operator_helper'));
    expect_any_error(@() lobpcg(initialVectors, operatorA, ...
        'lobpcg_missing_b_helper'));
end

function test_too_many_inputs_warning
    [initialVectors, operatorA] = makeProblemData();
    assertWarningId(@() lobpcg(initialVectors, operatorA, [], [], [], [], [], [], []), ...
        'BLOPEX:lobpcg:TooManyInputs');
end

function test_too_many_scalars_warning
    [initialVectors, operatorA] = makeProblemData();
    tolerance = C.warningTolerance;
    maxIterations = C.shortMaxIterations;
    quiet = C.quiet;
    assertWarningId(@() lobpcg(initialVectors, operatorA, tolerance, ...
        maxIterations, quiet, 42), 'BLOPEX:lobpcg:TooManyScalarInputs');
end

function test_too_many_handles_warning
    [initialVectors, operatorA] = makeProblemData();
    tolerance = C.warningTolerance;
    maxIterations = C.shortMaxIterations;
    quiet = C.quiet;
    assertWarningId(@() lobpcg(initialVectors, operatorA, @test_b_operator, ...
        @diagonal_preconditioner, @diagonal_preconditioner, ...
        tolerance, maxIterations, quiet), ...
        'BLOPEX:lobpcg:TooManyStringFunctionHandleInputs');
end

function test_default_parameters
    [initialVectors, operatorA] = makeProblemData();
    [eigenvectors, eigenvalues, ~, lambdaHistory, residualHistory] = ...
        lobpcg(initialVectors, operatorA);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert(all(isfinite(eigenvalues)));
    assert(size(lambdaHistory, 2) <= C.defaultMaxIterations);
    assert(size(residualHistory, 2) <= C.defaultMaxIterations - 1);
end

function test_verbosity_reporting
    [initialVectors, operatorA] = makeProblemData();
    matrixSize = C.matrixSize;
    tolerance = C.warningTolerance;
    maxIterations = C.shortMaxIterations;
    constraints = eye(matrixSize, 1);
    assert(~isempty(initialVectors) && ~isempty(operatorA) && ~isempty(constraints));

    handleOutput = captureSolverOutput(@() lobpcg(initialVectors, ...
        @test_operator, @test_b_operator, @diagonal_preconditioner, ...
        constraints, tolerance, maxIterations, 1));
    assert(has_substring(handleOutput, 'main operator is detected as an M-function'));
    assert(has_substring(handleOutput, 'second operator of the generalized eigenproblem'));
    assert(has_substring(handleOutput, 'preconditioner is detected as an M-function'));
    assert(has_substring(handleOutput, 'full matrix of 1 constraints'));

    sparseB = sparse(2 * eye(matrixSize));
    sparseOutput = captureSolverOutput(@() lobpcg(sparse(initialVectors), ...
        sparse(operatorA), sparseB, ...
        sparse(constraints), tolerance, maxIterations, 1));
    assert(has_substring(sparseOutput, 'sparse initial guess'));
    assert(has_substring(sparseOutput, 'main operator is detected as a sparse matrix'));
    assert(has_substring(sparseOutput, 'sparse matrix of 1 constraints'));

    characterOutput = captureSolverOutput(@() lobpcg(initialVectors, ...
        'lobpcg_test_operator', 'lobpcg_test_b_operator', ...
        'lobpcg_test_preconditioner', constraints, tolerance, ...
        maxIterations, 1));
    assert(has_substring(characterOutput, 'lobpcg_test_operator'));
    assert(has_substring(characterOutput, 'lobpcg_test_b_operator'));
    assert(has_substring(characterOutput, 'lobpcg_test_preconditioner'));
end

function test_dense_standard_problem
    [initialVectors, operatorA] = makeProblemData();
    [eigenvectors, eigenvalues, failureFlag] = ...
        solveStandardProblem(initialVectors, operatorA);
    assert(failureFlag == 0);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(eigenvalues, C.smallestEigenvalues, C.valueComparisonTolerance);
    assert_close(eigenvectors' * eigenvectors, eye(C.blockSize), C.standardTolerance);
end

function test_sparse_standard_problem
    [initialVectors, operatorA] = makeProblemData();
    [eigenvectors, eigenvalues, failureFlag] = ...
        solveStandardProblem(sparse(initialVectors), sparse(operatorA));
    assert(failureFlag == 0);
    assertEigenpairOutput(eigenvectors, eigenvalues, true, true);
    assert_close(eigenvalues, C.smallestEigenvalues, C.valueComparisonTolerance);
end

function test_function_handle_a
    [initialVectors, ~] = makeProblemData();
    [eigenvectors, eigenvalues, failureFlag] = ...
        solveStandardProblem(initialVectors, @test_operator);
    assert(failureFlag == 0);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(eigenvalues, C.smallestEigenvalues, C.valueComparisonTolerance);
end

function test_character_name_a
    [initialVectors, ~] = makeProblemData();
    [eigenvectors, eigenvalues, failureFlag] = ...
        solveStandardProblem(initialVectors, 'lobpcg_test_operator');
    assert(failureFlag == 0);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(eigenvalues, C.smallestEigenvalues, C.valueComparisonTolerance);
end

function test_numeric_b
    [initialVectors, operatorA] = makeProblemData();
    operatorB = 2 * eye(C.matrixSize);
    [eigenvectors, eigenvalues, failureFlag] = ...
        lobpcg(initialVectors, operatorA, operatorB, C.standardTolerance, ...
        C.standardMaxIterations, C.quiet);
    assert(failureFlag == 0);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(eigenvalues, C.smallestGeneralizedEigenvalues, ...
        C.valueComparisonTolerance);
    assert_close(eigenvectors' * operatorB * eigenvectors, ...
        eye(C.blockSize), C.standardTolerance);
end

function test_function_handle_b
    [initialVectors, operatorA] = makeProblemData();
    [eigenvectors, eigenvalues, failureFlag] = ...
        lobpcg(initialVectors, operatorA, @test_b_operator, ...
        C.standardTolerance, C.standardMaxIterations, C.quiet);
    assert(failureFlag == 0);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(eigenvalues, C.smallestGeneralizedEigenvalues, ...
        C.valueComparisonTolerance);
end

function test_character_name_b
    [initialVectors, operatorA] = makeProblemData();
    [eigenvectors, eigenvalues, failureFlag] = ...
        lobpcg(initialVectors, operatorA, 'lobpcg_test_b_operator', ...
        C.standardTolerance, C.standardMaxIterations, C.quiet);
    assert(failureFlag == 0);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(eigenvalues, C.smallestGeneralizedEigenvalues, ...
        C.valueComparisonTolerance);
end

function test_handle_preconditioner
    preconditionerCalls = 0;
    [initialVectors, operatorA] = makeProblemData();
    [~, eigenvalues, failureFlag] = lobpcg(initialVectors, operatorA, [], ...
        @counting_preconditioner, C.standardTolerance, ...
        C.standardMaxIterations, C.quiet);
    assert(failureFlag == 0);
    assert(preconditionerCalls > 0);
    assert(numel(eigenvalues) == C.blockSize && isreal(eigenvalues));
    assert_close(eigenvalues, C.smallestEigenvalues, C.valueComparisonTolerance);

    function output = counting_preconditioner(input)
        preconditionerCalls = preconditionerCalls + 1;
        output = diagonal_preconditioner(input);
    end
end

function test_character_preconditioner
    [initialVectors, operatorA] = makeProblemData();
    [~, eigenvalues, failureFlag] = lobpcg(initialVectors, operatorA, [], ...
        'lobpcg_test_preconditioner', C.standardTolerance, ...
        C.standardMaxIterations, C.quiet);
    assert(failureFlag == 0);
    assert(numel(eigenvalues) == C.blockSize && isreal(eigenvalues));
    assert_close(eigenvalues, C.smallestEigenvalues, C.valueComparisonTolerance);
end

function test_standard_constraints
    [initialVectors, operatorA] = makeProblemData();
    constraints = eye(C.matrixSize, 1);
    [eigenvectors, eigenvalues, failureFlag] = ...
        lobpcg(initialVectors, operatorA, constraints, C.standardTolerance, ...
        C.standardMaxIterations, C.quiet);
    assert(failureFlag == 0);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(eigenvalues, C.constrainedEigenvalues, C.valueComparisonTolerance);
    assert_close(constraints' * eigenvectors, zeros(1, C.blockSize), ...
        C.standardTolerance);
    assertResidualNormsWithinTolerance(operatorA, [], [], ...
        eigenvectors, eigenvalues, C.standardTolerance);
end

function test_non_invariant_standard_constraints
    [initialVectors, operatorA] = makeProblemData();
    % Columns mix all eigenvectors of A, so span(constraints) is not A-invariant.
    coordinateIndex = (1:C.matrixSize)';
    constraints = [ones(C.matrixSize, 1), coordinateIndex / C.matrixSize];
    nullBasis = null(constraints');
    projectedEigenvalues = sort(eig(nullBasis' * operatorA * nullBasis));
    expectedEigenvalues = projectedEigenvalues(1:C.blockSize);

    [eigenvectors, eigenvalues] = lobpcg(initialVectors, ...
        operatorA, constraints, C.standardTolerance, 40, C.quiet);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(eigenvalues, expectedEigenvalues, C.valueComparisonTolerance);
    assert_close(constraints' * eigenvectors, ...
        zeros(size(constraints, 2), C.blockSize), C.constraintTolerance);
    assert_close(eigenvectors' * eigenvectors, eye(C.blockSize), ...
        C.standardTolerance);
    assertResidualNormsWithinTolerance(operatorA, [], constraints, ...
        eigenvectors, eigenvalues, C.valueComparisonTolerance);
end

function test_generalized_constraints
    [initialVectors, operatorA] = makeProblemData();
    operatorB = 2 * eye(C.matrixSize);
    constraints = eye(C.matrixSize, 1);
    [eigenvectors, eigenvalues, failureFlag] = lobpcg(initialVectors, operatorA, ...
        operatorB, constraints, C.standardTolerance, ...
        C.standardMaxIterations, C.quiet);
    assert(failureFlag == 0);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(eigenvalues, C.constrainedGeneralizedEigenvalues, ...
        C.valueComparisonTolerance);
    assert_close(constraints' * operatorB * eigenvectors, ...
        zeros(1, C.blockSize), C.standardTolerance);
    assertResidualNormsWithinTolerance(operatorA, operatorB, [], ...
        eigenvectors, eigenvalues, C.standardTolerance);
end

function test_non_invariant_generalized_constraints
    [initialVectors, operatorA] = makeProblemData();
    coordinateIndex = (1:C.matrixSize)';
    operatorB = 2 * eye(C.matrixSize);
    constraints = [ones(C.matrixSize, 1), coordinateIndex / C.matrixSize];
    nullBasis = null((operatorB * constraints)');
    projectedEigenvalues = sort(eig( ...
        nullBasis' * operatorA * nullBasis, ...
        nullBasis' * operatorB * nullBasis));
    expectedEigenvalues = projectedEigenvalues(1:C.blockSize);

    [eigenvectors, eigenvalues] = lobpcg(initialVectors, ...
        operatorA, operatorB, constraints, C.standardTolerance, 40, C.quiet);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(eigenvalues, expectedEigenvalues, C.valueComparisonTolerance);
    assert_close(constraints' * operatorB * eigenvectors, ...
        zeros(size(constraints, 2), C.blockSize), C.constraintTolerance);
    assert_close(eigenvectors' * operatorB * eigenvectors, ...
        eye(C.blockSize), C.standardTolerance);
    assertResidualNormsWithinTolerance(operatorA, operatorB, constraints, ...
        eigenvectors, eigenvalues, C.valueComparisonTolerance);
end

function test_final_residual_norms
    [initialVectors, operatorA] = makeProblemData();
    [stdVectors, stdValues, stdFlag] = solveStandardProblem( ...
        initialVectors, operatorA);
    assert(stdFlag == 0);
    assertResidualNormsWithinTolerance(operatorA, [], [], ...
        stdVectors, stdValues, C.standardTolerance);

    operatorB = 2 * eye(C.matrixSize);
    [genVectors, genValues, genFlag] = lobpcg(initialVectors, operatorA, ...
        operatorB, C.standardTolerance, C.standardMaxIterations, C.quiet);
    assert(genFlag == 0);
    assertResidualNormsWithinTolerance(operatorA, operatorB, [], ...
        genVectors, genValues, C.standardTolerance);
end

function test_complex_problem
    [initialVectors, operatorA] = makeProblemData();
    operatorA(1, 2) = 1i;
    operatorA(2, 1) = -1i;
    initialVectors = initialVectors + 1i * randn(size(initialVectors));
    [eigenvectors, eigenvalues, failureFlag] = lobpcg(initialVectors, ...
        operatorA, C.complexTolerance, C.complexMaxIterations, C.quiet);
    assert(failureFlag == 0);
    assert(max(abs(imag(eigenvalues))) < C.realEigenvalueTolerance);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, false);
    assert_close(eigenvectors' * eigenvectors, eye(C.blockSize), ...
        C.standardTolerance);
end

function test_single_precision_problem
    [initialVectors, operatorA] = makeProblemData();
    [eigenvectors, eigenvalues] = lobpcg(single(initialVectors), single(operatorA), ...
        single(C.singleTolerance), C.standardMaxIterations, C.quiet);
    assert(size(eigenvectors, 2) == C.blockSize);
    assert(isa(eigenvectors, 'single') && isreal(eigenvectors));
    assert(isa(eigenvalues, 'single'));
    assert(numel(eigenvalues) == C.blockSize);
    assert_close(double(eigenvalues), C.smallestEigenvalues, C.singleValueTolerance);
end

function test_partial_convergence
    [initialVectors, operatorA] = makeProblemData();
    initialVectors(:, 1) = eye(C.matrixSize, 1);
    [~, eigenvalues, failureFlag] = ...
        solveStandardProblem(initialVectors, operatorA);
    assert(failureFlag == 0);
    assert(numel(eigenvalues) == C.blockSize && isreal(eigenvalues));
    assert_close(eigenvalues, C.smallestEigenvalues, C.valueComparisonTolerance);
end

function test_immediate_convergence
    [~, operatorA] = makeProblemData();
    initialVectors = eye(C.matrixSize, C.blockSize);
    [eigenvectors, eigenvalues, failureFlag, lambdaHistory, residualHistory] = ...
        lobpcg(initialVectors, operatorA, C.standardTolerance, ...
        C.immediateMaxIterations, C.quiet);
    assert(failureFlag == 0);
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(eigenvalues, C.smallestEigenvalues, C.historyTolerance);
    assert(size(lambdaHistory, 2) == 1);
    assert(isempty(residualHistory));
end

function test_incomplete_convergence
    [initialVectors, operatorA] = makeProblemData();
    [~, ~, failureFlag] = lobpcg(initialVectors, operatorA, ...
        C.strictTolerance, C.shortMaxIterations, C.quiet);
    assert(failureFlag == 1);
end

function test_history_endpoints
    [initialVectors, operatorA] = makeProblemData();
    % Reconstruct the initial Rayleigh-Ritz step to verify column 1 of histories.
    gramXBX = chol(initialVectors' * initialVectors);
    orthonormalX0 = initialVectors / gramXBX;
    gramXAX = (orthonormalX0' * operatorA * orthonormalX0);
    gramXAX = 0.5 * (gramXAX + gramXAX');
    [coordX0, diagLambda0] = eig(gramXAX, eye(C.blockSize));
    expectedLambda0 = diag(diagLambda0);
    ritzX0 = orthonormalX0 * coordX0;
    initialResiduals = operatorA * ritzX0 - bsxfun(@times, ritzX0, expectedLambda0');
    expectedResidual0 = sqrt(sum(abs(initialResiduals).^2, 1))';

    [eigenvectors, eigenvalues, failureFlag, lambdaHistory, residualHistory] = ...
        solveStandardProblem(initialVectors, operatorA);
    assert(failureFlag == 0);
    iterationCount = size(lambdaHistory, 2);
    assert(iterationCount > 1);
    assert(size(residualHistory, 2) == iterationCount - 1);
    assert_close(lambdaHistory(:, 1), expectedLambda0, C.historyTolerance);
    assert_close(residualHistory(:, 1), expectedResidual0, C.historyTolerance);
    assert_close(lambdaHistory(:, end), eigenvalues, C.valueComparisonTolerance);
    assert(all(residualHistory(:, end) < residualHistory(:, 1)));
    finalResiduals = operatorA * eigenvectors - ...
        bsxfun(@times, eigenvectors, eigenvalues');
    finalResidualNorms = sqrt(sum(abs(finalResiduals).^2, 1))';
    assert(all(finalResidualNorms <= C.standardTolerance));
end

function test_rank_deficient_residual
    [initialVectors, operatorA] = makeProblemData();
    tolerance = C.standardTolerance;
    maxIterations = C.residualRankMaxIterations;
    quiet = C.quiet;
    % The preconditioner deliberately collapses all residual columns to rank one.
    assertWarningId(@() lobpcg(initialVectors, operatorA, [], ...
        @rank_deficient_preconditioner, tolerance, ...
        maxIterations, quiet), ...
        'BLOPEX:lobpcg:ResidualNotFullRank');
end

function test_explicit_gram_path
    [~, operatorA] = makeProblemData();
    initialVectors = eye(C.matrixSize, C.blockSize) + ...
        C.nearExactPerturbation * randn(C.matrixSize, C.blockSize);
    [~, eigenvalues, failureFlag] = ...
        lobpcg(initialVectors, operatorA, C.strictTolerance, ...
        C.shortMaxIterations, C.quiet);
    assert(failureFlag == 1);
    assert_close(eigenvalues, C.smallestEigenvalues, C.valueComparisonTolerance);
end

function test_histories_and_diagnostics
    [initialVectors, operatorA] = makeProblemData();
    existingFigures = findall(0, 'Type', 'figure');
    previousFigureVisibility = get(0, 'DefaultFigureVisible');
    set(0, 'DefaultFigureVisible', 'off');
    figureCleanup = onCleanup(@() close_new_figures(existingFigures));
    visibilityCleanup = onCleanup(@() ...
        set(0, 'DefaultFigureVisible', previousFigureVisibility));
    % Verbosity level 2 creates two diagnostics; close only figures created here.
    [~, ~, ~, lambdaHistory, residualHistory] = ...
        solveWithDiagnostics(initialVectors, operatorA);
    currentFigures = findall(0, 'Type', 'figure');
    createdFigures = currentFigures(~ismember(currentFigures, existingFigures));
    assert(size(lambdaHistory, 1) == C.blockSize);
    assert(size(residualHistory, 1) == C.blockSize);
    assert(numel(createdFigures) == 2, ...
        'Expected verbosity diagnostics to create two figures.');
    clear visibilityCleanup figureCleanup
end

function test_sparsity_warning
    [initialVectors, operatorA] = makeProblemData();
    constraints = eye(C.matrixSize, 1);
    tolerance = C.standardTolerance;
    maxIterations = C.shortMaxIterations;
    assertWarningId(@() lobpcg(sparse(initialVectors), operatorA, ...
        constraints, tolerance, maxIterations, 1), ...
        'BLOPEX:lobpcg:SparsityInconsistent');
end

function test_identity_regression
    nSingle = 10;
    [vec1, val1, flag1] = lobpcg(ones(nSingle, 1), eye(nSingle), ...
        C.standardTolerance, C.immediateMaxIterations, C.quiet);
    assert(flag1 == 0);
    assert_close(val1, 1, C.historyTolerance);
    assert_close(vec1' * vec1, 1, C.historyTolerance);

    nBlock = 15;
    blockSize = 2;
    [vec2, val2, flag2] = lobpcg(randn(nBlock, blockSize), eye(nBlock), ...
        C.standardTolerance, C.immediateMaxIterations, C.quiet);
    assert(flag2 == 0);
    assert_close(val2, ones(blockSize, 1), C.historyTolerance);
    assert_close(vec2' * vec2, eye(blockSize), C.standardTolerance);
end

function test_elastic_rod
    n = 20;
    m = 2;
    [operatorA, operatorB] = make_elastic_rod_matrices(n);
    [eigenvectors, eigenvalues] = lobpcg(randn(n, m), operatorA, operatorB, ...
        1e-2, 50, C.quiet);
    eigenvalues = sort(real(eigenvalues(:)));
    exactValues = sort(real(eig(operatorA, operatorB)));
    relativeError = abs(eigenvalues(1) - exactValues(1)) / abs(exactValues(1));
    assert(relativeError < 1e-6, ...
        'ElasticRod relative eigenvalue error %.3e exceeded 1e-6.', relativeError);
    assert_close(eigenvectors' * operatorB * eigenvectors, eye(m), 1e-6);
end

function test_fiedler_and_largest_via_negation
    n = 12;
    p = 2;
    adjacency = diag(ones(n - 1, 1), 1) + diag(ones(n - 1, 1), -1);
    laplacian = diag(sum(adjacency, 2)) - adjacency;
    angles = pi * (0:n - 1)' / n;
    analyticValues = 2 * (1 - cos(angles));
    analyticVectors = cos(((0:n - 1)' + 0.5) * angles');

    % Smallest eigenvalues (including exact zero eigenvalue of Neumann Laplacian).
    [smallVectors, smallValues, smallFlag] = lobpcg(analyticVectors(:, 1:p), ...
        laplacian, C.standardTolerance, 20, C.quiet);
    assert(smallFlag == 0);
    smallValues = sort(real(smallValues(:)));
    assert(abs(smallValues(1)) < 1e-13, ...
        'Expected zero smallest eigenvalue, got %.3e.', smallValues(1));
    assert_close(smallValues(2:end), analyticValues(2:p), 1e-11);
    assertResidualNormsWithinTolerance(laplacian, [], [], ...
        smallVectors, smallValues, 1e-10);

    % Fiedler vector from a rough step-function guess.
    fiedlerGuess = [ones(n / 2, 1); -ones(n - n / 2, 1)];
    initialGuess = [ones(n, 1), fiedlerGuess];
    [~, fiedlerValues, fiedlerFlag] = lobpcg(initialGuess, laplacian, ...
        1e-10, 40, C.quiet);
    assert(fiedlerFlag == 0);
    fiedlerValues = sort(real(fiedlerValues(:)));
    assert_close(fiedlerValues, analyticValues(1:2), 1e-10);

    % Largest eigenvalues via -A, cross-checked with analytic values and eigs.
    [largeVectors, negLargeValues, largeFlag] = lobpcg( ...
        analyticVectors(:, end - p + 1:end), -laplacian, ...
        C.standardTolerance, 20, C.quiet);
    assert(largeFlag == 0);
    largeValues = sort(-real(negLargeValues(:)));
    expectedLarge = sort(analyticValues(end - p + 1:end));
    assert_close(largeValues, expectedLarge, 1e-11);
    assertResidualNormsWithinTolerance(laplacian, [], [], ...
        largeVectors, -real(negLargeValues(:)), 1e-10);
    eigsLarge = sort(real(eigs(sparse(laplacian), p, 'la')));
    assert_close(largeValues, eigsLarge, 1e-10);
end

function test_hermitian_generalized_and_mixed
    n = 12;
    for blockSize = [1, 2]
        rawH = rand(n, n) + 1i * rand(n, n);
        Hdouble = 10 * eye(n) + rawH + rawH';
        rawB = rand(n, n) + 1i * rand(n, n);
        Bdouble = 10 * eye(n) + rawB * rawB';
        Xdouble = randn(n, blockSize) + 1i * randn(n, blockSize);

        exactStd = sort(real(eig(Hdouble)));
        exactGen = sort(real(eig(Hdouble, Bdouble)));

        % Standard double-complex and mixed complex H + real B = I.
        [vecStd, valStd, flagStd] = lobpcg(Xdouble, Hdouble, 1e-7, 99, C.quiet);
        assert(flagStd == 0);
        assert(max(abs(imag(valStd))) < 1e-10);
        [~, valRealB, flagRealB] = lobpcg(Xdouble, Hdouble, eye(n), 1e-7, 99, C.quiet);
        assert(flagRealB == 0);
        assert_close(sort(real(valStd(:))), exactStd(1:blockSize), 1e-6);
        assert_close(sort(real(valRealB(:))), sort(real(valStd(:))), 1e-6);
        assert_hermitian_relative_residual(Hdouble, eye(n), vecStd, valStd, 1e-5);

        % Generalized dense complex Hermitian B in double and single precision.
        [vecGenD, valGenD, flagGenD] = lobpcg(Xdouble, Hdouble, Bdouble, ...
            1e-7, 99, C.quiet);
        assert(flagGenD == 0);
        assert_close(sort(real(valGenD(:))), exactGen(1:blockSize), 1e-6);
        assert_hermitian_relative_residual(Hdouble, Bdouble, vecGenD, valGenD, 1e-5);

        [vecGenS, valGenS, flagGenS] = lobpcg(single(Xdouble), single(Hdouble), ...
            single(Bdouble), single(1e-3), 99, C.quiet);
        assert(flagGenS == 0);
        assert(isa(vecGenS, 'single') && isa(valGenS, 'single'));
        assert_close(sort(real(double(valGenS(:)))), exactGen(1:blockSize), 5e-3);
        assert_hermitian_relative_residual(Hdouble, Bdouble, ...
            double(vecGenS), double(valGenS), 5e-2);
    end
end

function test_tolerance_single_negative
    n = 50;
    m = 3;
    operatorA = single(diag(-(1:n)));
    initialVectors = single(randn(n, m));
    [eigenvectors, eigenvalues, failureFlag] = lobpcg(initialVectors, operatorA, ...
        single(1.25e-5), 80, C.quiet);
    assert(failureFlag == 0);
    assert(isa(eigenvectors, 'single') && isa(eigenvalues, 'single'));
    expected = sort(-(n - m + 1:n)');
    actual = sort(real(double(eigenvalues(:))));
    assert(max(abs(actual - expected) ./ abs(expected)) < 1e-5, ...
        'Single-precision negative spectrum relative error exceeded 1e-5.');
end

function test_mixed_precision_single_operator_and_preconditioner
    n = 30;
    m = 2;
    initialDouble = randn(n, m);
    % Double initial vectors with single operatorA exercises the
    % isa(blockVectorR, 'single') branch while blockVectorAR stays double.
    operatorASingle = single(diag(1:n));
    [vecMixedA, valMixedA, flagMixedA] = lobpcg(initialDouble, operatorASingle, ...
        single(1e-4), 80, C.quiet);
    assert(flagMixedA == 0);
    assert(isa(vecMixedA, 'single') && isa(valMixedA, 'single'));
    assert_close(sort(double(valMixedA(:))), [1; 2], 5e-3);

    % Double problem with a single-precision preconditioner handle.
    operatorADouble = diag(1:n);
    invDiagSingle = single(1 ./ (1:n)');
    singlePrec = @(vectors) bsxfun(@times, invDiagSingle, single(vectors));
    [~, valMixedT, flagMixedT] = lobpcg(initialDouble, operatorADouble, [], ...
        singlePrec, 1e-8, 60, C.quiet);
    assert(flagMixedT == 0);
    assert(isa(valMixedT, 'double'));
    assert_close(sort(valMixedT(:)), [1; 2], 1e-6);
end

function test_mikota_pair
    for caseSpec = {[20, 2], [128, 10]}
        n = caseSpec{1}(1);
        m = caseSpec{1}(2);
        [Ksparse, Msparse, Kfun, Mfun, precSingle, exactValues] = ...
            make_mikota_pair(n, m);
        initialVectors = randn(n, m);
        [~, computedValues, failureFlag] = lobpcg(initialVectors, Kfun, Mfun, ...
            precSingle, 1e-6, 40, C.quiet);
        assert(failureFlag == 0);
        computedValues = sort(real(computedValues(:)));
        relativeError = max(abs(exactValues - computedValues) ./ exactValues);
        toleranceBound = 100 * m * n * n * eps('double');
        assert(relativeError <= toleranceBound, ...
            'MikotaPair(n=%d) relative error %.3e exceeded %.3e.', ...
            n, relativeError, toleranceBound);

        opts = struct('tol', 1e-6, 'maxit', 50, 'v0', initialVectors(:, 1));
        eigsValues = sort(real(eigs(Ksparse, Msparse, m, 'sm', opts)));
        assert(max(abs(exactValues - eigsValues) ./ exactValues) <= toleranceBound);
    end
end

function test_sakurai_direct_and_inverse
    % Direct Sakurai matrix (O(n^4) condition number).
    nDirect = 30;
    mDirect = 2;
    [~, sakuraiFun, exactDirect] = make_sakurai_operator(nDirect, mDirect);
    [~, directValues, directFlag] = lobpcg(randn(nDirect, mDirect), ...
        sakuraiFun, 1e-8, 2500, C.quiet);
    assert(directFlag == 0);
    directValues = sort(real(directValues(:)));
    directError = max(abs(exactDirect - directValues) ./ exactDirect);
    directBound = 100 * nDirect^3 * eps('double');
    assert(directError <= directBound, ...
        'Direct Sakurai(n=%d) relative error %.3e exceeded %.3e.', ...
        nDirect, directError, directBound);

    % Inverse Sakurai matrix via sparse Cholesky and negated operator handle.
    nInverse = 500;
    mInverse = 3;
    [sakuraiSparse, ~, exactInverse] = make_sakurai_operator(nInverse, mInverse);
    cholR = chol(sakuraiSparse);
    invOperator = @(vectors) cholR \ (cholR' \ vectors);
    negInvOperator = @(vectors) -invOperator(vectors);
    initialVectors = randn(nInverse, mInverse);
    [~, negInvValues] = lobpcg(initialVectors, negInvOperator, 1e-9, 8, C.quiet);
    computedInverse = sort(1 ./ (-real(negInvValues(:))));
    inverseBound = 100 * nInverse^3 * eps('double');
    inverseError = max(abs(exactInverse - computedInverse) ./ exactInverse);
    assert(inverseError <= inverseBound, ...
        'Inverse Sakurai(n=%d) relative error %.3e exceeded %.3e.', ...
        nInverse, inverseError, inverseBound);

    opts = struct('issym', 1, 'isreal', 1, 'tol', 1e-9, 'maxit', 20, ...
        'v0', initialVectors(:, 1));
    eigsInvValues = sort(1 ./ real(eigs(invOperator, nInverse, mInverse, 'la', opts)));
    assert(max(abs(exactInverse - eigsInvValues) ./ exactInverse) <= inverseBound);
end

function test_low_rank_and_nonsymmetric_graceful_exit
    warningState = warning;
    warningCleanup = onCleanup(@() warning(warningState));
    warning('off', 'all');

    % Rank-10 positive semidefinite matrix in R^(100x100) (90 zero eigenvalues).
    factors = randn(100, 10);
    lowRankA = factors * factors';
    initialQ = randn(100, 4);
    [~, smallVals] = lobpcg(initialQ, lowRankA, 1e-12, 40, C.quiet);
    assert(all(isfinite(smallVals)));
    assert(max(abs(real(smallVals))) < 1e-10);

    [~, negLargeVals] = lobpcg(initialQ, -lowRankA, 1e-12, 40, C.quiet);
    assert(all(isfinite(negLargeVals)));
    assert(all(-real(negLargeVals) > 0));

    % Mildly nonsymmetric nilpotent matrix should exit gracefully without crashing.
    nonsymmetricA = zeros(10, 10);
    nonsymmetricA(1, 2) = 1;
    [vecsNonsym, valsNonsym, flagNonsym] = lobpcg(ones(10, 1), ...
        nonsymmetricA, 1e-8, 20, C.quiet);
    assert(all(isfinite(valsNonsym)) && all(isfinite(vecsNonsym(:))));
    assert(flagNonsym == 0 || flagNonsym == 1);
    clear warningCleanup
end

function test_max_iterations_history_lengths
    n = 50;
    m = 4;
    [sakuraiSparse, ~, ~] = make_sakurai_operator(n, m);
    initialVectors = randn(n, m);
    for maxIter = 1:3
        [~, vals, flag, lambdaHistory, residualHistory] = lobpcg( ...
            initialVectors, sakuraiSparse, 1e-14, maxIter, C.quiet);
        assert(flag == 1);
        assert(isequal(size(lambdaHistory), [m, maxIter]));
        assert(isequal(size(residualHistory), [m, maxIter - 1]));
        assert(all(isfinite(vals)));
    end

    % Default maxIterations = min(n, 20) = 20 on an ill-conditioned operator.
    [~, ~, defaultFlag, defaultLambdaHistory, defaultResidualHistory] = ...
        lobpcg(initialVectors, sakuraiSparse);
    assert(defaultFlag == 1);
    assert(isequal(size(defaultLambdaHistory), [m, 20]));
    assert(isequal(size(defaultResidualHistory), [m, 19]));
end

function test_badly_scaled_initial_vectors
    n = 50;
    m = 3;
    operatorA = diag(1:n);
    operatorB = diag(1 + (1:n) / n);
    baseVectors = randn(n, m);
    scaledVectors = bsxfun(@times, baseVectors, [1e-1, 1e-4, 1e-7]);

    [vecStd, valStd, flagStd] = lobpcg(scaledVectors, operatorA, ...
        1e-8, 120, C.quiet);
    assert(flagStd == 0);
    assert_close(sort(valStd(:)), (1:m)', 1e-6);
    assert_close(vecStd' * vecStd, eye(m), 1e-8);

    [vecGen, valGen, flagGen] = lobpcg(scaledVectors, operatorA, operatorB, ...
        1e-8, 120, C.quiet);
    assert(flagGen == 0);
    expectedGen = sort(diag(operatorA) ./ diag(operatorB));
    assert_close(sort(valGen(:)), expectedGen(1:m), 1e-6);
    assert_close(vecGen' * operatorB * vecGen, eye(m), 1e-8);
end

function test_ill_conditioned_gram_on_restart
    % Regression: when restart is already 1 (e.g., iteration 1) and the
    % [X R] Gram matrix is flagged ill-conditioned, lobpcg used to rebuild
    % gramA from cleared variables ("Reference to a cleared variable
    % gramXAR"). Shadow cond so that every Gram matrix looks ill-conditioned.
    condPath = tempname;
    assert(mkdir(condPath), 'Unable to create temporary cond directory.');
    pathBefore = path;
    condCleanup = onCleanup(@() restore_test_environment(condPath, pathBefore));
    write_helper(fullfile(condPath, 'cond.m'), ...
        sprintf(['function c = cond(varargin)\n', ...
         'c = 1e10;\n', ...
         'end\n']));
    addpath(condPath, '-begin');
    rehash;
    assert(strcmpi(which('cond'), fullfile(condPath, 'cond.m')), ...
        'Expected the shadowing cond.m to take precedence.');

    gridSize = 20;
    n = gridSize^2;
    m = 3;
    oneD = spdiags(ones(gridSize, 1) * [-1, 2, -1], -1:1, gridSize, gridSize);
    operatorA = kron(speye(gridSize), oneD) + kron(oneD, speye(gridSize));
    initialVectors = randn(n, m);
    quiet = C.quiet;
    eigenvectors = [];
    eigenvalues = [];
    expectedWarningId = 'BLOPEX:lobpcg:IllConditioning';
    warningState = warning;
    [previousWarningMessage, previousWarningId] = lastwarn;
    warningCleanup = onCleanup(@() restore_warning_state(warningState, ...
        previousWarningMessage, previousWarningId));
    warning('on', expectedWarningId);
    lastwarn('', '');
    capturedOutput = evalc(['[eigenvectors, eigenvalues] = lobpcg(', ...
        'initialVectors, operatorA, 1e-8, 5, quiet);']);
    [~, actualWarningId] = lastwarn;
    assert(ischar(capturedOutput));
    assert(strcmp(actualWarningId, expectedWarningId), ...
        'Expected warning %s, received %s.', expectedWarningId, actualWarningId);
    assert(isequal(size(eigenvectors), [n, m]));
    assert(numel(eigenvalues) == m);
    assert(all(isfinite(eigenvalues)) && all(isfinite(eigenvectors(:))));
    clear warningCleanup condCleanup
end

function [eigenvectors, eigenvalues, failureFlag, lambdaHistory, residualHistory] = ...
        solveStandardProblem(initialVectors, operatorA, tolerance, maxIterations)
    if nargin < 3
        tolerance = C.standardTolerance;
        maxIterations = C.standardMaxIterations;
    end
    [eigenvectors, eigenvalues, failureFlag, lambdaHistory, residualHistory] = ...
        lobpcg(initialVectors, operatorA, tolerance, maxIterations, C.quiet);
end

function assertEigenpairOutput(eigenvectors, eigenvalues, expectSparse, expectReal)
    assert(size(eigenvectors, 2) == C.blockSize);
    assert(numel(eigenvalues) == C.blockSize);
    assert(issparse(eigenvectors) == expectSparse);
    assert(isreal(eigenvectors) == expectReal);
    assert(isreal(eigenvalues));
end

function assertResidualNormsWithinTolerance(operatorA, operatorB, ...
        constraints, eigenvectors, eigenvalues, tolerance)
    if isempty(operatorB)
        residuals = operatorA * eigenvectors - ...
            bsxfun(@times, eigenvectors, eigenvalues');
        if ~isempty(constraints)
            gramY = 0.5 * (constraints' * constraints + ...
                (constraints' * constraints)');
            residuals = residuals - ...
                constraints * (gramY \ (constraints' * residuals));
        end
    else
        operatorBVectors = operatorB * eigenvectors;
        residuals = operatorA * eigenvectors - ...
            bsxfun(@times, operatorBVectors, eigenvalues');
        if ~isempty(constraints)
            operatorBConstraints = operatorB * constraints;
            gramY = 0.5 * (constraints' * operatorBConstraints + ...
                (constraints' * operatorBConstraints)');
            residuals = residuals - operatorBConstraints * ...
                (gramY \ (constraints' * residuals));
        end
    end
    residualNorms = sqrt(sum(abs(residuals).^2, 1));
    assert(all(residualNorms <= tolerance), ...
        'Expected residual 2-norms <= %.3e, got max %.3e.', ...
        tolerance, max(residualNorms));
end

function assertWarningId(action, expectedWarningId)
    % Preserve warning configuration and the caller's previous lastwarn state.
    warningState = warning;
    [previousWarningMessage, previousWarningId] = lastwarn;
    cleanup = onCleanup(@() restore_warning_state(warningState, ...
        previousWarningMessage, previousWarningId));
    if exist('OCTAVE_VERSION', 'builtin') ~= 0
        mean(1);
    end
    warning('on', expectedWarningId);
    lastwarn('', '');
    action();
    [~, actualWarningId] = lastwarn;
    assert(strcmp(actualWarningId, expectedWarningId), ...
        'Expected warning %s, received %s.', expectedWarningId, actualWarningId);
    clear cleanup
end

function restore_warning_state(warningState, warningMessage, warningId)
    warning(warningState);
    lastwarn(warningMessage, warningId);
end

function output = captureSolverOutput(action)
    assert(isa(action, 'function_handle'));
    output = evalc('action();');
end

function tf = has_substring(text, pattern)
    tf = ~isempty(strfind(text, pattern));
end

function [eigenvectors, eigenvalues, failureFlag, lambdaHistory, residualHistory] = ...
        solveWithDiagnostics(initialVectors, operatorA)
    tolerance = C.standardTolerance;
    maxIterations = C.standardMaxIterations;
    capturedOutput = evalc(['[eigenvectors, eigenvalues, failureFlag, ', ...
        'lambdaHistory, residualHistory] = lobpcg(initialVectors, ', ...
        'operatorA, tolerance, maxIterations, 2);']);
    assert(ischar(capturedOutput));
end

function close_new_figures(existingFigures)
    allFigures = findall(0, 'Type', 'figure');
    createdFigures = allFigures(~ismember(allFigures, existingFigures));
    createdFigures = createdFigures(isgraphics(createdFigures));
    if ~isempty(createdFigures)
        close(createdFigures);
    end
end

function [initialVectors, operatorA] = makeProblemData
    initialVectors = randn(C.matrixSize, C.blockSize);
    operatorA = diag(1:C.matrixSize);
end

function output = test_operator(input)
    output = diag(1:size(input, 1)) * input;
end

function output = test_b_operator(input)
    output = 2 * input;
end

function output = diagonal_preconditioner(input)
    output = diag(1:size(input, 1)) \ input;
end

function output = rank_deficient_preconditioner(input)
    output = zeros(size(input), 'like', input);
    output(:, 1) = input(:, 1);
end

function expect_error(action, expectedIdentifier)
    try
        action();
    catch exception
        assert(strcmp(exception.identifier, expectedIdentifier), ...
            'Expected %s, got %s.', expectedIdentifier, exception.identifier);
        return
    end
    error('LOBPCG:test:ExpectedError', 'Expected error %s was not raised.', ...
        expectedIdentifier);
end

function expect_any_error(action)
    try
        action();
    catch
        return
    end
    error('LOBPCG:test:ExpectedError', 'Expected an error, but none was raised.');
end

function assert_close(actual, expected, tolerance)
    assert(isequal(size(actual), size(expected)), ...
        'Size mismatch: actual is %s; expected is %s.', ...
        mat2str(size(actual)), mat2str(size(expected)));
    difference = norm(actual - expected, 'fro');
    assert(difference <= tolerance, ...
        'Expected error <= %.3e, got %.3e.', tolerance, difference);
end

function assert_hermitian_relative_residual(H, B, vectors, values, tolerance)
    values = real(values(:));
    for col = 1:numel(values)
        hv = H * vectors(:, col);
        bv = B * vectors(:, col);
        relRes = norm(hv - values(col) * bv) / max(norm(hv), eps('double'));
        assert(relRes <= tolerance, ...
            'Hermitian relative residual %.3e exceeded %.3e.', relRes, tolerance);
    end
end

function [operatorA, operatorB] = make_elastic_rod_matrices(n)
    rodLength = 1.0;
    elementLength = rodLength / n;
    rho = 7.85e3;
    area = 1e-4;
    youngModulus = 2.1e11;
    massScale = rho * area * elementLength / 6;
    stiffnessScale = youngModulus * area / elementLength;
    offDiag = ones(n - 1, 1);
    operatorA = stiffnessScale * (diag([2 * ones(n - 1, 1); 1]) - ...
        diag(offDiag, 1) - diag(offDiag, -1));
    operatorB = massScale * (diag([4 * ones(n - 1, 1); 2]) + ...
        diag(offDiag, 1) + diag(offDiag, -1));
end

function [Ksparse, Msparse, Kfun, Mfun, precSingle, exactValues] = ...
        make_mikota_pair(n, m)
    d0 = (2 * n - 1:-2:1)';
    d1 = -(n - 1:-1:1)';
    mDiag = 1 ./ (1:n)';
    Ksparse = spdiags([[d1; 0], d0, [0; d1]], -1:1, n, n);
    Msparse = spdiags(mDiag, 0, n, n);
    Kfun = @(x) apply_mikota_k(d0, d1, x);
    Mfun = @(x) bsxfun(@times, mDiag, x);

    % Single-precision tridiagonal Cholesky factor of K for mixed-precision preconditioning.
    l0 = zeros(n, 1, 'single');
    l1 = zeros(n - 1, 1, 'single');
    l0(1) = sqrt(single(d0(1)));
    for idx = 1:n - 1
        l1(idx) = single(d1(idx)) / l0(idx);
        l0(idx + 1) = sqrt(single(d0(idx + 1)) - l1(idx) * l1(idx));
    end
    LsingleAsSparse = spdiags([[double(l1); 0], double(l0)], [-1, 0], n, n);
    precSingle = @(x) single(LsingleAsSparse' \ (LsingleAsSparse \ double(x)));
    exactValues = ((1:m)') .^ 2;
end

function y = apply_mikota_k(d0, d1, x)
    y = bsxfun(@times, d0, x);
    y(1:end - 1, :) = y(1:end - 1, :) + bsxfun(@times, d1, x(2:end, :));
    y(2:end, :) = y(2:end, :) + bsxfun(@times, d1, x(1:end - 1, :));
end

function [sakuraiSparse, sakuraiFun, exactValues] = make_sakurai_operator(n, m)
    e = ones(n, 1);
    d0 = [5; 6 * ones(n - 2, 1); 5];
    sakuraiSparse = spdiags([e, -4 * e, d0, -4 * e, e], -2:2, n, n);
    sakuraiFun = @(x) apply_sakurai(x);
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
end
