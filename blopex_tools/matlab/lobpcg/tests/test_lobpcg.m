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
        run_case('ends histories with the postprocessing step', @test_history_ends_with_postprocessing), ...
        run_case('goes on with rank-deficient residuals', @test_rank_deficient_residual), ...
        run_case('recomputes A*X for nearly dependent residuals in single', @test_residual_refresh_single), ...
        run_case('goes on when the 1-D Laplacian runs out of space', @test_laplacian_coordinate_start), ...
        run_case('goes on when a perturbed projector runs out of space', @test_perturbed_projector), ...
        run_case('goes on out of space with constraints', @test_perturbed_projector_constraints), ...
        run_case('uses explicit Gram matrices near convergence', @test_explicit_gram_path), ...
        run_case('returns histories and produces diagnostics', @test_histories_and_diagnostics), ...
        run_case('reports sparse-constraint mismatch', @test_sparsity_warning), ...
        run_case('solves degenerate identity regression cases', @test_identity_regression), ...
        run_case('solves ElasticRod generalized FEM problem', @test_elastic_rod), ...
        run_case('computes Fiedler vector and largest eigenpairs via negation', @test_fiedler_and_largest_via_negation), ...
        run_case('solves generalized complex Hermitian and single-complex problems', @test_hermitian_generalized_and_mixed), ...
        run_case('nears a tight single-precision tolerance on negative spectrum', @test_tolerance_single_negative), ...
        run_case('supports mixed double/single operators and preconditioners', @test_mixed_precision_single_operator_and_preconditioner), ...
        run_case('solves MikotaPair with matrix-free operators and single-precision preconditioner', @test_mikota_pair), ...
        run_case('solves direct and inverse Sakurai ill-conditioned problems', @test_sakurai_direct_and_inverse), ...
        run_case('exits gracefully on low-rank PSD and nonsymmetric matrices', @test_low_rank_and_nonsymmetric_graceful_exit), ...
        run_case('matches exact history lengths for maxIterations caps', @test_max_iterations_history_lengths), ...
        run_case('handles badly scaled initial vector columns', @test_badly_scaled_initial_vectors), ...
        run_case('survives ill-conditioned Gram matrix on restart', @test_ill_conditioned_gram_on_restart), ...
        run_case('solves preconditioned standard problem with non-invariant constraints', @test_non_invariant_preconditioned_standard), ...
        run_case('solves preconditioned generalized FEM problem with non-invariant constraints', @test_non_invariant_preconditioned_generalized), ...
        run_case('solves complex Hermitian generalized problem with non-invariant constraints', @test_non_invariant_complex_hermitian_constraints), ...
        run_case('solves single and mixed-precision problems with non-invariant constraints', @test_non_invariant_single_and_mixed_precision), ...
        run_case('handles badly scaled and rank-deficient non-invariant constraints', @test_non_invariant_scaling_and_rank_errors), ...
        run_case('stays stable under forced iterations with non-invariant constraints', @test_non_invariant_forced_iteration_stability), ...
        run_case('solves ill-conditioned Sakurai problem with non-invariant constraints', @test_non_invariant_sakurai_and_history), ...
        run_case('runs only the initial and final steps for maxIterations = 0', @test_max_iterations_zero), ...
        run_case('rejects invalid maxIterations and residualTolerance', @test_invalid_scalar_inputs), ...
        run_case('accepts string function names and integer initial vectors', @test_string_and_integer_inputs), ...
        run_case('does not warn about sparsity without constraints', @test_no_sparsity_warning_without_constraints), ...
        run_case('handles a preconditioner that projects out the constraints', @test_preconditioner_projecting_constraints), ...
        run_case('skips the final step if X''*B*X is not positive definite', @test_final_gram_not_positive_definite), ...
        run_case('restarts or stops if the Gram matrix is not positive definite', @test_gram_not_positive_definite_restart_and_stop), ...
        run_case('stops or skips the final step if the Gram matrices are not finite', @test_non_finite_gram_matrices), ...
        run_case('sets failureFlag from the final residual norms', @test_failure_flag_matches_final_residuals), ...
        run_case('converges with nearly dependent constraints', @test_ill_conditioned_constraints), ...
        run_case('reports operator outputs of a wrong size', @test_operator_output_size)];
    
    passed = sum([results.passed]);
    fprintf('\nLOBPCG test suite: %d passed, %d failed.\n', ...
        passed, numel(results) - passed);
    for result = results(~[results.passed])
        fprintf('  FAIL: %s\n%s\n', result.name, result.message);
    end
    
    assert(passed == numel(results), 'LOBPCG test suite failed.');
    fprintf(['Note: the duplicate matrix-size parser condition has been removed. ', ...
        'Distributed-array branches require Parallel Computing Toolbox; ', ...
        'the gather fallback requires pre-R2016a MATLAB.\n']);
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
    write_helper(fullfile(helperPath, 'lobpcg_test_flaky_b.m'), ...
        sprintf(['function output = lobpcg_test_flaky_b(input)\n', ...
         '%% 2*I, but -2*I on the second call; lobpcg_test_flaky_b(''reset'') restarts\n', ...
         'persistent calls\n', ...
         'if ischar(input)\n', ...
         '    calls = 0;\n', ...
         '    output = [];\n', ...
         '    return\n', ...
         'end\n', ...
         'calls = calls + 1;\n', ...
         'output = 2 * input;\n', ...
         'if calls == 2\n', ...
         '    output = -output;\n', ...
         'end\n', ...
         'end\n']));
    write_helper(fullfile(helperPath, 'lobpcg_test_nan_a.m'), ...
        sprintf(['function output = lobpcg_test_nan_a(input, failAt)\n', ...
         '%% diag(1:n), but NaN on call failAt; lobpcg_test_nan_a(''reset'', failAt) restarts\n', ...
         'persistent calls failing\n', ...
         'if ischar(input)\n', ...
         '    calls = 0;\n', ...
         '    failing = failAt;\n', ...
         '    output = [];\n', ...
         '    return\n', ...
         'end\n', ...
         'calls = calls + 1;\n', ...
         'output = diag(1:size(input, 1)) * input;\n', ...
         'if calls == failing\n', ...
         '    output(:) = NaN;\n', ...
         'end\n', ...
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
    assert(size(lambdaHistory, 2) <= C.defaultMaxIterations + 2);
    assert(isequal(size(residualHistory), size(lambdaHistory)));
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
    projectedEigenvalues = sort(real(eig(nullBasis' * operatorA * nullBasis)));
    expectedEigenvalues = projectedEigenvalues(1:C.blockSize);

    [eigenvectors, eigenvalues, failureFlag] = lobpcg(initialVectors, ...
        operatorA, constraints, C.standardTolerance, 100, C.quiet);
    assert(failureFlag == 0, ...
        'Expected convergence (failureFlag == 0) for non-invariant standard constraints.');
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(sort(eigenvalues(:)), expectedEigenvalues, C.standardTolerance);
    assert_close(constraints' * eigenvectors, ...
        zeros(size(constraints, 2), C.blockSize), 1e-11);
    assert_close(eigenvectors' * eigenvectors, eye(C.blockSize), 1e-11);
    assertResidualNormsWithinTolerance(operatorA, [], constraints, ...
        eigenvectors, eigenvalues, C.standardTolerance);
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
    offDiag = 0.15 * ones(C.matrixSize - 1, 1);
    operatorB = diag(1 + coordinateIndex / C.matrixSize) + ...
        diag(offDiag, 1) + diag(offDiag, -1);
    constraints = [ones(C.matrixSize, 1), coordinateIndex / C.matrixSize];
    nullBasis = null((operatorB * constraints)');
    projectedEigenvalues = sort(real(eig( ...
        nullBasis' * operatorA * nullBasis, ...
        nullBasis' * operatorB * nullBasis)));
    expectedEigenvalues = projectedEigenvalues(1:C.blockSize);

    [eigenvectors, eigenvalues, failureFlag] = lobpcg(initialVectors, ...
        operatorA, operatorB, constraints, C.standardTolerance, 150, C.quiet);
    assert(failureFlag == 0, ...
        'Expected convergence (failureFlag == 0) for non-invariant generalized constraints.');
    assertEigenpairOutput(eigenvectors, eigenvalues, false, true);
    assert_close(sort(eigenvalues(:)), expectedEigenvalues, C.standardTolerance);
    assert_close(constraints' * operatorB * eigenvectors, ...
        zeros(size(constraints, 2), C.blockSize), 1e-11);
    assert_close(eigenvectors' * operatorB * eigenvectors, ...
        eye(C.blockSize), 1e-11);
    assertResidualNormsWithinTolerance(operatorA, operatorB, constraints, ...
        eigenvectors, eigenvalues, C.standardTolerance);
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
    % Only the initial and the postprocessing Rayleigh-Ritz steps.
    assert(isequal(size(lambdaHistory), [C.blockSize, 2]));
    assert(isequal(size(residualHistory), [C.blockSize, 2]));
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
    [coordX0, diagLambda0] = eig(gramXAX);
    expectedLambda0 = diag(diagLambda0);
    ritzX0 = orthonormalX0 * coordX0;
    initialResiduals = operatorA * ritzX0 - bsxfun(@times, ritzX0, expectedLambda0');
    expectedResidual0 = sqrt(sum(abs(initialResiduals).^2, 1))';

    [eigenvectors, eigenvalues, failureFlag, lambdaHistory, residualHistory] = ...
        solveStandardProblem(initialVectors, operatorA);
    assert(failureFlag == 0);
    historyLength = size(lambdaHistory, 2);
    assert(historyLength > 2);
    assert(size(residualHistory, 2) == historyLength);
    assert_close(lambdaHistory(:, 1), expectedLambda0, C.historyTolerance);
    assert_close(residualHistory(:, 1), expectedResidual0, C.historyTolerance);
    assert_close(lambdaHistory(:, end), eigenvalues, C.valueComparisonTolerance);
    assert(all(residualHistory(:, end) < residualHistory(:, 1)));
    finalResiduals = operatorA * eigenvectors - ...
        bsxfun(@times, eigenvectors, eigenvalues');
    finalResidualNorms = sqrt(sum(abs(finalResiduals).^2, 1))';
    assert(all(finalResidualNorms <= C.standardTolerance));
end

function test_history_ends_with_postprocessing
    % As in SciPy's lobpcg, the histories have one column per Rayleigh-Ritz
    % step: the initial one, one per iteration, and the final postprocessing,
    % whose column holds the returned eigenvalues and their residual norms.
    [initialVectors, operatorA] = makeProblemData();

    % One iteration without convergence; the residual history was empty.
    [vectors, values, flag, lambdaHistory, residualHistory] = lobpcg( ...
        initialVectors, operatorA, C.strictTolerance, 1, C.quiet);
    assert(flag == 1);
    assert(isequal(size(lambdaHistory), [C.blockSize, 3]));
    assert(isequal(size(residualHistory), [C.blockSize, 3]));
    assert(isequal(lambdaHistory(:, end), values));
    assert_close(residualHistory(:, end), ...
        residual_norms(operatorA, [], [], vectors, values), C.historyTolerance);

    % A converged run keeps the residuals of the step that converged.
    [vectors, values, flag, lambdaHistory, residualHistory] = ...
        solveStandardProblem(initialVectors, operatorA);
    assert(flag == 0);
    assert(isequal(size(residualHistory), size(lambdaHistory)));
    assert(any(residualHistory(:, end - 2) > C.standardTolerance));
    assert(all(min(residualHistory(:, 1:end - 1), [], 2) <= C.standardTolerance));
    assert(isequal(lambdaHistory(:, end), values));
    assert_close(residualHistory(:, end), ...
        residual_norms(operatorA, [], [], vectors, values), C.historyTolerance);

    % Generalized problem with constraints: projected A*x - lambda*B*x.
    e = ones(C.matrixSize, 1);
    operatorB = full(spdiags([e / 6, 4 * e / 6, e / 6], -1:1, ...
        C.matrixSize, C.matrixSize));
    constraints = [e, linspace(-1, 1, C.matrixSize)'];
    [vectors, values, flag, lambdaHistory, residualHistory] = lobpcg( ...
        initialVectors, operatorA, operatorB, constraints, ...
        C.standardTolerance, C.standardMaxIterations, C.quiet);
    assert(flag == 0);
    assert(isequal(size(residualHistory), size(lambdaHistory)));
    assert(isequal(lambdaHistory(:, end), values));
    assert_close(residualHistory(:, end), residual_norms(operatorA, ...
        operatorB, constraints, vectors, values), C.historyTolerance);
end

function test_rank_deficient_residual
    [initialVectors, operatorA] = makeProblemData();
    tolerance = C.standardTolerance;
    maxIterations = C.residualRankMaxIterations;
    % The preconditioner deliberately collapses all residual columns to
    % rank one: lobpcg.m goes on with the one direction left, gh-27325,
    % instead of stopping with the warning ResidualNotFullRank. Every trial
    % subspace contains the iterates, so the Ritz values do not increase.
    warningState = warning;
    [previousWarningMessage, previousWarningId] = lastwarn;
    cleanup = onCleanup(@() restore_warning_state(warningState, ...
        previousWarningMessage, previousWarningId));
    if exist('OCTAVE_VERSION', 'builtin') ~= 0
        mean(1);
    end
    lastwarn('', '');
    [~, ~, ~, lambdaHistory] = lobpcg(initialVectors, operatorA, [], ...
        @rank_deficient_preconditioner, tolerance, maxIterations, C.quiet);
    [~, warningId] = lastwarn;
    assert(~strcmp(warningId, 'BLOPEX:lobpcg:ResidualNotFullRank'), ...
        'lobpcg stopped with the warning %s.', warningId);
    assert(size(lambdaHistory, 2) == maxIterations + 2, ...
        'The iterations stopped after %d of %d steps.', ...
        size(lambdaHistory, 2) - 2, maxIterations);
    assert(all(all(diff(lambdaHistory, 1, 2) <= ...
        1e-10 * max(abs(lambdaHistory(:))))), 'The Ritz values increased.');
    clear cleanup
end

function test_residual_refresh_single
    % Near attainable accuracy in single, the residuals computed from the
    % recurrence-updated A*X can be nearly dependent, and their Cholesky
    % factorization then fails; lobpcg.m recomputes A*X and the residuals
    % instead of stopping. Before this retry was added, this run stopped
    % after about 230 of 2000 steps, with relative eigenvalue errors of 0.9
    % in MATLAB and 3 in GNU Octave; with it, all steps ran, with errors of
    % 1e-3 to 2e-3.
    n = 50;
    m = 3;
    maxIterations = 2000;
    [sakuraiSparse, ~, exactValues] = make_sakurai_operator(n, m);
    initialVectors = single(sin((1:n)' * (1:m) + 3));
    [~, values, ~, lambdaHistory] = lobpcg(initialVectors, ...
        single(full(sakuraiSparse)), 1e-9, maxIterations, C.quiet);
    assert(size(lambdaHistory, 2) == maxIterations + 2, ...
        'The iterations stopped after %d of %d steps.', ...
        size(lambdaHistory, 2) - 2, maxIterations);
    valueError = max(abs(sort(double(values(:))) - exactValues) ./ exactValues);
    assert(valueError <= 1e-2, ...
        'Sakurai(n=%d) in single: relative eigenvalue error %.3e.', ...
        n, valueError);
end

function test_laplacian_coordinate_start
    % As test_laplacian_coordinate_start in SciPy. From the first k
    % coordinate vectors, the residuals of the 1-D Laplacian are all
    % multiples of the next coordinate vector, so not full rank, and the
    % iterates gain one coordinate vector per step: lobpcg.m runs out of
    % space, and must go on in the space that is left.
    n = 100;
    operatorA = 2 * eye(n) - diag(ones(n - 1, 1), 1) - ...
        diag(ones(n - 1, 1), -1);
    failures = {};
    for blockSize = 2:4
        exactValues = 2 - 2 * cos(pi * (1:blockSize)' / (n + 1));
        [values, failureFlag, warningId] = run_recording_last_warning( ...
            eye(n, blockSize), operatorA, 1e-6, 1000);
        valueError = max(abs(values - exactValues) ./ exactValues);
        if failureFlag ~= 0 || ~(valueError <= 1e-6)
            failures{end + 1} = sprintf(['k = %d: failureFlag %d, ', ...
                'relative eigenvalue error %.1e, last warning ''%s'''], ...
                blockSize, failureFlag, valueError, warningId); %#ok<AGROW>
        end
    end
    assert(isempty(failures), '%s', strjoin(failures, sprintf('\n')));
end

function test_perturbed_projector
    % As test_perturbed_projector in SciPy: an orthogonal projector with
    % its spectrum spread by epsilon, d eigenvalues in (0, epsilon] and
    % n - d in (1, 1 + epsilon]. Once the k iterates lie in the invariant
    % subspace of the d smallest, so do the residuals, orthogonal to the
    % iterates: they span at most d - k < k directions. From the 'cluster'
    % start, in that subspace, this holds at the first step; from the
    % 'generic' start, a few steps later. lobpcg.m runs out of space, and
    % must go on in the space that is left and return accurate eigenvalues.
    n = 100;
    i = (1:n)';
    % The orthogonal matrix of the discrete sine transform DST-I.
    V = sqrt(2 / (n + 1)) * sin(pi * (i * i') / (n + 1));
    cases = {1e-4, 4, 5, 'cluster'; 1e-4, 4, 6, 'cluster'; ...
        1e-6, 3, 5, 'cluster'; 1e-6, 4, 6, 'generic'};
    failures = {};
    for c = 1:size(cases, 1)
        [epsilon, blockSize, d, start] = cases{c, :};
        lam = [epsilon * (1:d)' / d; 1 + epsilon * (1:n - d)' / (n - d)];
        operatorA = V * diag(lam) * V';
        operatorA = (operatorA + operatorA') / 2;
        if strcmp(start, 'cluster')
            initialVectors = V(:, 1:d) * sin((1:d)' * (1:blockSize) + 3);
        else
            initialVectors = sin(i * (1:blockSize) + 3);
        end
        [values, failureFlag, warningId] = run_recording_last_warning( ...
            initialVectors, operatorA, 1e-10, 100);
        exactValues = lam(1:blockSize);
        valueError = max(abs(values - exactValues) ./ exactValues);
        if failureFlag ~= 0 || ~(valueError <= 1e-6)
            failures{end + 1} = sprintf(['epsilon %.0e, k = %d, d = %d, ', ...
                '%s start: failureFlag %d, relative eigenvalue error %.1e, ', ...
                'last warning ''%s'''], epsilon, blockSize, d, start, ...
                failureFlag, valueError, warningId); %#ok<AGROW>
        end
    end
    assert(isempty(failures), '%s', strjoin(failures, sprintf('\n')));
end

function test_perturbed_projector_constraints
    % As test_perturbed_projector_constraints in SciPy: two cases of
    % test_perturbed_projector with constraints Y, two eigenvectors of the
    % cluster near 1, so the k smallest eigenvalues stay, with or without
    % operatorB = 2*I. The residuals and directions that lobpcg.m keeps
    % when they are numerically dependent are then projected onto the
    % operatorB-orthogonal complement of Y again, gh-27325.
    n = 100;
    i = (1:n)';
    V = sqrt(2 / (n + 1)) * sin(pi * (i * i') / (n + 1));
    cases = {1e-4, 4, 5, 'cluster'; 1e-6, 4, 6, 'generic'};
    failures = {};
    for c = 1:size(cases, 1)
        [epsilon, blockSize, d, start] = cases{c, :};
        lam = [epsilon * (1:d)' / d; 1 + epsilon * (1:n - d)' / (n - d)];
        operatorA = V * diag(lam) * V';
        operatorA = (operatorA + operatorA') / 2;
        if strcmp(start, 'cluster')
            initialVectors = V(:, 1:d) * sin((1:d)' * (1:blockSize) + 3);
        else
            initialVectors = sin(i * (1:blockSize) + 3);
        end
        constraints = V(:, d + 1:d + 2);
        for scale = [1, 2]
            if scale == 1
                operatorB = [];
            else
                operatorB = scale * eye(n);
            end
            [vectors, values, failureFlag, warningId] = ...
                run_constrained_recording_last_warning(initialVectors, ...
                operatorA, operatorB, constraints, 1e-10, 100);
            exactValues = lam(1:blockSize) / scale;
            valueError = max(abs(values - exactValues) ./ exactValues);
            leak = max(max(abs(constraints' * (scale * vectors))));
            if failureFlag ~= 0 || ~(valueError <= 1e-6) || ~(leak <= 1e-12)
                failures{end + 1} = sprintf(['epsilon %.0e, k = %d, ', ...
                    'd = %d, %s start, B = %d*I: failureFlag %d, ', ...
                    'relative eigenvalue error %.1e, constraint leak %.1e, ', ...
                    'last warning ''%s'''], epsilon, blockSize, d, start, ...
                    scale, failureFlag, valueError, leak, warningId); %#ok<AGROW>
            end
        end
    end
    assert(isempty(failures), '%s', strjoin(failures, sprintf('\n')));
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
    % As test_tolerance_float32 in SciPy, which ignores its warnings: for
    % diag(-(1:50)) in single precision, tol = 1.25e-5 is about the floor of
    % the residual norms, eps(single(1))*norm(A, 'fro') = 2.5e-5, so
    % failureFlag is 1 for about 40% of the initial vectors, but the final
    % residual norms stay close to the tolerance.
    n = 50;
    m = 3;
    operatorA = single(diag(-(1:n)));
    initialVectors = single(randn(n, m));
    tolerance = single(1.25e-5);
    [eigenvectors, eigenvalues, failureFlag, ~, residualHistory] = lobpcg( ...
        initialVectors, operatorA, tolerance, 80, C.quiet);
    assert(failureFlag == any(residualHistory(:, end) > tolerance));
    assert(all(residualHistory(:, end) <= 4 * tolerance), ...
        'Final residual norms %s exceed 4*tolerance.', ...
        mat2str(double(residualHistory(:, end)'), 3));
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
        assert(isequal(size(lambdaHistory), [m, maxIter + 2]));
        assert(isequal(size(residualHistory), [m, maxIter + 2]));
        assert(all(isfinite(vals)));
    end

    % Default maxIterations = min(n, 20) = 20 on an ill-conditioned operator.
    [~, ~, defaultFlag, defaultLambdaHistory, defaultResidualHistory] = ...
        lobpcg(initialVectors, sakuraiSparse);
    assert(defaultFlag == 1);
    assert(isequal(size(defaultLambdaHistory), [m, 22]));
    assert(isequal(size(defaultResidualHistory), [m, 22]));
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

function test_non_invariant_preconditioned_standard
    n = 60;
    m = 3;
    e = ones(n, 1);
    operatorA = full(spdiags([-e, 2 * e, -e], -1:1, n, n));
    t = linspace(-1, 1, n)';
    constraints = [ones(n, 1), t, sin(2 * t)];
    nullBasis = null(constraints');
    exactValues = sort(real(eig(nullBasis' * operatorA * nullBasis)));
    expectedValues = exactValues(1:m);
    initialVectors = randn(n, m);

    [~, unprecVals, unprecFlag, unprecHist] = lobpcg(initialVectors, ...
        operatorA, constraints, C.standardTolerance, 400, C.quiet);
    assert(unprecFlag == 0);
    assert_close(sort(unprecVals(:)), expectedValues, 1e-8);

    cholA = chol(operatorA);
    invAPrec = @(vectors) cholA \ (cholA' \ vectors);
    [precVecs, precVals, precFlag, precHist] = lobpcg(initialVectors, ...
        operatorA, [], invAPrec, constraints, C.standardTolerance, 80, C.quiet);
    assert(precFlag == 0);
    assert_close(sort(precVals(:)), expectedValues, 1e-10);
    assert_close(constraints' * precVecs, zeros(size(constraints, 2), m), 1e-11);
    assert_close(precVecs' * precVecs, eye(m), 1e-11);
    assertResidualNormsWithinTolerance(operatorA, [], constraints, ...
        precVecs, precVals, C.standardTolerance);
    assert(size(precHist, 2) < size(unprecHist, 2), ...
        'Expected A^-1 preconditioner (%d iters) to beat unpreconditioned (%d iters).', ...
        size(precHist, 2), size(unprecHist, 2));

    % Also verify a non-exact SPD preconditioner whose range does not leave span(Y) invariant.
    shiftedChol = chol(operatorA + 0.25 * diag(1 + (1:n) / n));
    shiftedPrec = @(vectors) shiftedChol \ (shiftedChol' \ vectors);
    [shiftVecs, shiftVals, shiftFlag] = lobpcg(initialVectors, ...
        operatorA, [], shiftedPrec, constraints, C.standardTolerance, 120, C.quiet);
    assert(shiftFlag == 0);
    assert_close(sort(shiftVals(:)), expectedValues, 1e-10);
    assert_close(constraints' * shiftVecs, zeros(size(constraints, 2), m), 1e-11);
    assertResidualNormsWithinTolerance(operatorA, [], constraints, ...
        shiftVecs, shiftVals, C.standardTolerance);
end

function test_non_invariant_preconditioned_generalized
    n = 60;
    m = 3;
    e = ones(n, 1);
    stiffnessK = full(spdiags([-e, 2 * e, -e], -1:1, n, n));
    massM = full(spdiags([e / 6, 4 * e / 6, e / 6], -1:1, n, n));
    t = linspace(-1, 1, n)';
    constraints = [ones(n, 1), t, sin(3 * t)];
    nullBasis = null((massM * constraints)');
    exactValues = sort(real(eig( ...
        nullBasis' * stiffnessK * nullBasis, ...
        nullBasis' * massM * nullBasis)));
    expectedValues = exactValues(1:m);
    initialVectors = randn(n, m);

    cholK = chol(stiffnessK);
    precK = @(vectors) cholK \ (cholK' \ vectors);

    % Numeric matrix operators A, B with preconditioner T = K^-1 (T ~= B^-1).
    [vecsNum, valsNum, flagNum] = lobpcg(initialVectors, ...
        stiffnessK, massM, constraints, precK, 1e-10, 80, C.quiet);
    assert(flagNum == 0);
    assert_close(sort(valsNum(:)), expectedValues, 1e-10);
    assert_close(constraints' * massM * vecsNum, zeros(size(constraints, 2), m), 1e-11);
    assert_close(vecsNum' * massM * vecsNum, eye(m), 1e-11);
    assertResidualNormsWithinTolerance(stiffnessK, massM, constraints, ...
        vecsNum, valsNum, 1e-10);

    % Function-handle operators A, B, T with non-invariant constraints.
    kFun = @(vectors) stiffnessK * vectors;
    mFun = @(vectors) massM * vectors;
    [vecsFun, valsFun, flagFun] = lobpcg(initialVectors, ...
        kFun, mFun, precK, constraints, 1e-10, 80, C.quiet);
    assert(flagFun == 0);
    assert_close(sort(valsFun(:)), expectedValues, 1e-10);
    assert_close(constraints' * massM * vecsFun, zeros(size(constraints, 2), m), 1e-11);
    assert_close(vecsFun' * massM * vecsFun, eye(m), 1e-11);
    assertResidualNormsWithinTolerance(stiffnessK, massM, constraints, ...
        vecsFun, valsFun, 1e-10);
end

function test_non_invariant_complex_hermitian_constraints
    n = 30;
    m = 2;
    s = 2;
    rawH = randn(n, n) + 1i * randn(n, n);
    operatorH = 15 * eye(n) + (rawH + rawH') / sqrt(n);
    rawB = randn(n, n) + 1i * randn(n, n);
    operatorB = 4 * eye(n) + (rawB * rawB') / n;
    constraints = randn(n, s) + 1i * randn(n, s);
    nullBasis = null((operatorB * constraints)');
    exactValues = sort(real(eig( ...
        nullBasis' * operatorH * nullBasis, ...
        nullBasis' * operatorB * nullBasis)));
    expectedValues = exactValues(1:m);
    initialVectors = randn(n, m) + 1i * randn(n, m);

    % Unpreconditioned complex generalized non-invariant constraints.
    [vecsU, valsU, flagU] = lobpcg(initialVectors, operatorH, operatorB, ...
        constraints, 1e-8, 150, C.quiet);
    assert(flagU == 0);
    assert(max(abs(imag(valsU))) < C.realEigenvalueTolerance);
    assert_close(sort(real(valsU(:))), expectedValues, 1e-7);
    assert_close(constraints' * operatorB * vecsU, zeros(s, m), 1e-11);
    assert_close(vecsU' * operatorB * vecsU, eye(m), 1e-11);
    assertResidualNormsWithinTolerance(operatorH, operatorB, constraints, ...
        vecsU, real(valsU), 1e-7);

    % Preconditioned complex generalized non-invariant constraints.
    cholH = chol(operatorH);
    precH = @(vectors) cholH \ (cholH' \ vectors);
    [vecsP, valsP, flagP] = lobpcg(initialVectors, operatorH, operatorB, ...
        constraints, precH, 1e-8, 80, C.quiet);
    assert(flagP == 0);
    assert(max(abs(imag(valsP))) < C.realEigenvalueTolerance);
    assert_close(sort(real(valsP(:))), expectedValues, 1e-7);
    assert_close(constraints' * operatorB * vecsP, zeros(s, m), 1e-11);
    assert_close(vecsP' * operatorB * vecsP, eye(m), 1e-11);
    assertResidualNormsWithinTolerance(operatorH, operatorB, constraints, ...
        vecsP, real(valsP), 1e-7);
end

function test_non_invariant_single_and_mixed_precision
    % Full single-precision generalized preconditioned solve with non-invariant constraints.
    nSingle = 40;
    mSingle = 2;
    e = ones(nSingle, 1);
    kDouble = full(spdiags([-e, 2 * e, -e], -1:1, nSingle, nSingle));
    mDouble = full(spdiags([e / 6, 4 * e / 6, e / 6], -1:1, nSingle, nSingle));
    tSingle = linspace(-1, 1, nSingle)';
    yDouble = [ones(nSingle, 1), tSingle];
    nullSingle = null((mDouble * yDouble)');
    exactSingle = sort(real(eig( ...
        nullSingle' * kDouble * nullSingle, ...
        nullSingle' * mDouble * nullSingle)));
    cholKSingle = single(chol(kDouble));
    precSingleOnly = @(vectors) cholKSingle \ (cholKSingle' \ single(vectors));
    [vecsS, valsS, flagS] = lobpcg(single(randn(nSingle, mSingle)), ...
        single(kDouble), single(mDouble), single(yDouble), precSingleOnly, ...
        single(1e-4), 80, C.quiet);
    assert(flagS == 0);
    assert(isa(vecsS, 'single') && isa(valsS, 'single'));
    assert_close(sort(real(double(valsS(:)))), exactSingle(1:mSingle), 2e-4);
    assert_close(yDouble' * mDouble * double(vecsS), zeros(2, mSingle), 1e-5);
    assertResidualNormsWithinTolerance(kDouble, mDouble, yDouble, ...
        double(vecsS), real(double(valsS)), 5e-4);

    % Double-precision MikotaPair with single-precision preconditioner and non-invariant constraints.
    nMikota = 64;
    mMikota = 4;
    [Ksparse, Msparse, Kfun, Mfun, precMixed] = make_mikota_pair(nMikota, mMikota);
    tMikota = linspace(-1, 1, nMikota)';
    yMikota = [ones(nMikota, 1), tMikota, tMikota .^ 2];
    Kdense = full(Ksparse);
    Mdense = full(Msparse);
    nullMikota = null((Mdense * yMikota)');
    exactMikota = sort(real(eig( ...
        nullMikota' * Kdense * nullMikota, ...
        nullMikota' * Mdense * nullMikota)));
    [vecsM, valsM, flagM] = lobpcg(randn(nMikota, mMikota), ...
        Kfun, Mfun, precMixed, yMikota, 1e-6, 80, C.quiet);
    assert(flagM == 0);
    assert(isa(vecsM, 'double') && isa(valsM, 'double'));
    assert_close(sort(real(valsM(:))), exactMikota(1:mMikota), 1e-7);
    assert_close(yMikota' * Mdense * vecsM, zeros(size(yMikota, 2), mMikota), 1e-11);
    assert_close(vecsM' * Mdense * vecsM, eye(mMikota), 1e-11);
    assertResidualNormsWithinTolerance(Kdense, Mdense, yMikota, ...
        vecsM, real(valsM), 1e-6);
end

function test_non_invariant_scaling_and_rank_errors
    n = 40;
    m = 2;
    e = ones(n, 1);
    operatorA = full(spdiags([-e, 2 * e, -e], -1:1, n, n));
    operatorB = full(spdiags([e / 6, 4 * e / 6, e / 6], -1:1, n, n));
    t = linspace(-1, 1, n)';
    baseY = [ones(n, 1), t, t .^ 2];
    scaledY = bsxfun(@times, baseY, [1e6, 1, 1e-7]);
    nullBasis = null((operatorB * baseY)');
    expectedValues = sort(real(eig( ...
        nullBasis' * operatorA * nullBasis, ...
        nullBasis' * operatorB * nullBasis)));
    expectedValues = expectedValues(1:m);
    cholA = chol(operatorA);
    precA = @(vectors) cholA \ (cholA' \ vectors);

    [vecs, vals, flag] = lobpcg(randn(n, m), operatorA, operatorB, ...
        scaledY, precA, 1e-9, 80, C.quiet);
    assert(flag == 0);
    assert_close(sort(vals(:)), expectedValues, 1e-9);
    normBaseY = bsxfun(@rdivide, baseY, sqrt(sum(baseY .^ 2, 1)));
    assert_close(normBaseY' * operatorB * vecs, zeros(size(baseY, 2), m), 1e-11);

    % Rank-deficient, zero-column, and non-finite constraints must error clearly.
    initialVectors = randn(n, m);
    quiet = C.quiet;
    rankDeficientY = [baseY(:, 1), 2 * baseY(:, 1)];
    zeroColY = [baseY(:, 1), zeros(n, 1)];
    nanColY = [baseY(:, 1), [NaN; ones(n - 1, 1)]];
    expect_error(@() lobpcg(initialVectors, operatorA, rankDeficientY, 1e-8, 20, quiet), ...
        'BLOPEX:lobpcg:ConstraintsNotFullRank');
    expect_error(@() lobpcg(initialVectors, operatorA, operatorB, rankDeficientY, 1e-8, 20, quiet), ...
        'BLOPEX:lobpcg:ConstraintsNotFullRank');
    expect_error(@() lobpcg(initialVectors, operatorA, zeroColY, 1e-8, 20, quiet), ...
        'BLOPEX:lobpcg:ConstraintsNotFullRank');
    expect_error(@() lobpcg(initialVectors, operatorA, nanColY, 1e-8, 20, quiet), ...
        'BLOPEX:lobpcg:ConstraintsNotFullRank');

    % Multi-column initial vectors that become rank-deficient only after projection.
    u = randn(n, 1);
    y = baseY(:, 1);
    collapsedX = [u + y, u + 2 * y];
    expect_error(@() lobpcg(collapsedX, operatorA, y, 1e-8, 20, quiet), ...
        'BLOPEX:lobpcg:ConstraintsTooTight');
    expect_error(@() lobpcg(collapsedX, operatorA, operatorB, y, 1e-8, 20, quiet), ...
        'BLOPEX:lobpcg:InitialNotFullRank');
end

function test_non_invariant_forced_iteration_stability
    % Regression: prolonged forced iterations (tol = 0) with strong preconditioning
    % and non-invariant constraints must not suffer exponential Lagrange-multiplier drift.
    n = 60;
    m = 3;
    e = ones(n, 1);
    stiffnessK = full(spdiags([-e, 2 * e, -e], -1:1, n, n));
    massM = full(spdiags([e / 6, 4 * e / 6, e / 6], -1:1, n, n));
    t = linspace(-1, 1, n)';
    constraints = [ones(n, 1), t, sin(2 * t)];
    cholK = chol(stiffnessK);
    precK = @(vectors) cholK \ (cholK' \ vectors);
    initialVectors = randn(n, m);

    % Standard preconditioned forced iterations.
    nullStd = null(constraints');
    exactStd = sort(real(eig(nullStd' * stiffnessK * nullStd)));
    [vecS, valS, flagS, ~, resHistS] = lobpcg(initialVectors, ...
        stiffnessK, [], precK, constraints, 0, 120, C.quiet);
    assert(flagS == 1);
    assert_close(sort(valS(:)), exactStd(1:m), 1e-12);
    assert_close(constraints' * vecS, zeros(size(constraints, 2), m), 1e-12);
    assert_close(vecS' * vecS, eye(m), 1e-12);
    % Column end - 1 is the last in-loop residual; end is postprocessing.
    assert(max(resHistS(:, end - 1)) <= 1e-11, ...
        'Standard forced-iteration residual drifted to %.3e.', max(resHistS(:, end - 1)));
    assertResidualNormsWithinTolerance(stiffnessK, [], constraints, ...
        vecS, valS, 1e-12);

    % Generalized preconditioned forced iterations.
    nullGen = null((massM * constraints)');
    exactGen = sort(real(eig( ...
        nullGen' * stiffnessK * nullGen, ...
        nullGen' * massM * nullGen)));
    [vecG, valG, flagG, ~, resHistG] = lobpcg(initialVectors, ...
        stiffnessK, massM, constraints, precK, 0, 120, C.quiet);
    assert(flagG == 1);
    assert_close(sort(valG(:)), exactGen(1:m), 1e-12);
    assert_close(constraints' * massM * vecG, zeros(size(constraints, 2), m), 1e-12);
    assert_close(vecG' * massM * vecG, eye(m), 1e-12);
    assert(max(resHistG(:, end - 1)) <= 1e-11, ...
        'Generalized forced-iteration residual drifted to %.3e.', max(resHistG(:, end - 1)));
    assertResidualNormsWithinTolerance(stiffnessK, massM, constraints, ...
        vecG, valG, 1e-12);
end

function test_non_invariant_sakurai_and_history
    n = 30;
    m = 2;
    [sakuraiSparse, ~, ~] = make_sakurai_operator(n, m);
    sakuraiDense = full(sakuraiSparse);
    [unconstrainedVecs, ~] = eig(sakuraiDense);
    constraints = [unconstrainedVecs(:, 1) + 0.5 * unconstrainedVecs(:, 5), ...
        linspace(-1, 1, n)'];
    nullBasis = null(constraints');
    exactValues = sort(real(eig(nullBasis' * sakuraiDense * nullBasis)));
    expectedValues = exactValues(1:m);
    initialVectors = randn(n, m);

    [vecs, vals, flag, lambdaHistory, residualHistory] = lobpcg( ...
        initialVectors, sakuraiDense, constraints, 1e-8, 2500, C.quiet);
    assert(flag == 0);
    assert_close(sort(vals(:)), expectedValues, 1e-8);
    assert_close(constraints' * vecs, zeros(size(constraints, 2), m), 1e-12);
    assert_close(vecs' * vecs, eye(m), 1e-12);
    assertResidualNormsWithinTolerance(sakuraiDense, [], constraints, ...
        vecs, vals, 1e-8);
    assert(size(lambdaHistory, 2) >= 2 && ...
        isequal(size(residualHistory), size(lambdaHistory)));
    assert(max(residualHistory(:, end)) < max(residualHistory(:, 1)));
    assert_close(sort(lambdaHistory(:, end)), sort(vals(:)), 1e-7);
end

function test_max_iterations_zero
    % maxIterations = 0 runs only the initial and the final Rayleigh-Ritz steps.
    [initialVectors, operatorA] = makeProblemData();
    [vectors, values, flag, lambdaHistory, residualHistory] = lobpcg( ...
        initialVectors, operatorA, C.standardTolerance, 0, C.quiet);
    assert(flag == 1);
    assert(isequal(size(lambdaHistory), [C.blockSize, 2]));
    assert(isequal(size(residualHistory), [C.blockSize, 2]));
    assert(isequal(lambdaHistory(:, end), values));
    assert_close(residualHistory(:, end), ...
        residual_norms(operatorA, [], [], vectors, values), C.historyTolerance);
end

function test_invalid_scalar_inputs
    [initialVectors, operatorA] = makeProblemData();
    tolerance = C.standardTolerance;
    maxIterations = C.standardMaxIterations;
    quiet = C.quiet;
    badIterations = {-1, Inf, 2.5, NaN};
    for caseIndex = 1:numel(badIterations)
        badValue = badIterations{caseIndex};
        expect_error(@() lobpcg(initialVectors, operatorA, tolerance, ...
            badValue, quiet), 'BLOPEX:lobpcg:InvalidMaxIterations');
    end
    badTolerances = {-1, NaN};
    for caseIndex = 1:numel(badTolerances)
        badValue = badTolerances{caseIndex};
        expect_error(@() lobpcg(initialVectors, operatorA, badValue, ...
            maxIterations, quiet), 'BLOPEX:lobpcg:InvalidResidualTolerance');
    end
    badVerbosity = {NaN, -1};
    for caseIndex = 1:numel(badVerbosity)
        badValue = badVerbosity{caseIndex};
        expect_error(@() lobpcg(initialVectors, operatorA, tolerance, ...
            maxIterations, badValue), 'BLOPEX:lobpcg:InvalidVerbosityLevel');
    end
end

function test_string_and_integer_inputs
    [initialVectors, operatorA] = makeProblemData();
    % Function names as string scalars (double quotes give char in Octave).
    [~, values, flag] = lobpcg(initialVectors, "lobpcg_test_operator", ...
        "lobpcg_test_b_operator", C.standardTolerance, ...
        C.standardMaxIterations, C.quiet);
    assert(flag == 0);
    assert_close(values, C.smallestGeneralizedEigenvalues, C.valueComparisonTolerance);
    % An empty string is a placeholder, as [] is, not a function name: the
    % preconditioner name after it is used, not ignored with a warning.
    [~, values, flag, lambdaHistory] = lobpcg(initialVectors, ...
        "lobpcg_test_operator", "lobpcg_test_b_operator", "", ...
        "lobpcg_test_preconditioner", C.standardTolerance, ...
        C.standardMaxIterations, C.quiet);
    [~, ~, ~, expectedHistory] = lobpcg(initialVectors, ...
        "lobpcg_test_operator", "lobpcg_test_b_operator", ...
        "lobpcg_test_preconditioner", C.standardTolerance, ...
        C.standardMaxIterations, C.quiet);
    assert(flag == 0 && isequal(size(lambdaHistory), size(expectedHistory)));
    assert_close(lambdaHistory, expectedHistory, C.valueComparisonTolerance);
    assert_close(values, C.smallestGeneralizedEigenvalues, C.valueComparisonTolerance);
    % Integer initial vectors are converted to double, with a warning.
    integerVectors = int32(round(10 * initialVectors));
    tolerance = C.standardTolerance;
    quiet = C.quiet;
    assertWarningId(@() lobpcg(integerVectors, operatorA, tolerance, 0, quiet), ...
        'BLOPEX:lobpcg:FirstInputNotFloat');
    % So are integer constraints and operator matrices.
    integerConstraints = int32([ones(C.matrixSize, 1), (1:C.matrixSize)']);
    assertWarningId(@() lobpcg(initialVectors, operatorA, integerConstraints, ...
        tolerance, 0, quiet), 'BLOPEX:lobpcg:ConstraintsNotFloat');
    integerOperator = int32(operatorA);
    assertWarningId(@() lobpcg(initialVectors, integerOperator, tolerance, 0, ...
        quiet), 'BLOPEX:lobpcg:OperatorNotFloat');
    warningState = warning;
    warningCleanup = onCleanup(@() warning(warningState));
    warning('off', 'BLOPEX:lobpcg:FirstInputNotFloat');
    warning('off', 'BLOPEX:lobpcg:ConstraintsNotFloat');
    warning('off', 'BLOPEX:lobpcg:OperatorNotFloat');
    [vectors, values, flag] = lobpcg(integerVectors, operatorA, ...
        C.standardTolerance, C.standardMaxIterations, C.quiet);
    assert(flag == 0 && isa(vectors, 'double'));
    assert_close(values, C.smallestEigenvalues, C.valueComparisonTolerance);
    [~, values, flag] = lobpcg(initialVectors, integerOperator, ...
        integerConstraints, C.standardTolerance, C.standardMaxIterations, C.quiet);
    [~, expected] = lobpcg(initialVectors, operatorA, ...
        double(integerConstraints), C.standardTolerance, ...
        C.standardMaxIterations, C.quiet);
    assert(flag == 0);
    assert_close(values, expected, C.valueComparisonTolerance);
    clear warningCleanup
end

function test_no_sparsity_warning_without_constraints
    [initialVectors, operatorA] = makeProblemData();
    warningState = warning('on', 'BLOPEX:lobpcg:SparsityInconsistent');
    warningCleanup = onCleanup(@() warning(warningState));
    if exist('OCTAVE_VERSION', 'builtin') ~= 0
        mean(1);
    end
    tolerance = C.standardTolerance;
    maxIterations = C.standardMaxIterations;
    lastwarn('', '');
    captureSolverOutput(@() lobpcg(sparse(initialVectors), operatorA, ...
        tolerance, maxIterations, 1));
    [~, warningId] = lastwarn;
    assert(~strcmp(warningId, 'BLOPEX:lobpcg:SparsityInconsistent'), ...
        'SparsityInconsistent was issued although no constraints were given.');
    clear warningCleanup
end

function test_preconditioner_projecting_constraints
    % A preconditioner that zeroes the constrained coordinates is exactly
    % singular on the constraints: lobpcg warns and projects its output
    % orthogonally instead of dividing by the zero matrix gramYT.
    n = 60;
    m = 3;
    e = ones(n, 1);
    operatorA = full(spdiags([-e, 2 * e, -e], -1:1, n, n));
    constraints = eye(n, 3);
    keep = [zeros(3, 1); ones(n - 3, 1)];
    projectedPreconditioner = @(x) mask_rows(keep, operatorA \ mask_rows(keep, x));
    nullBasis = null(constraints');
    exactValues = sort(real(eig(nullBasis' * operatorA * nullBasis)));
    initialVectors = randn(n, m);
    tolerance = C.standardTolerance;
    quiet = C.quiet;
    assertWarningId(@() lobpcg(initialVectors, operatorA, [], ...
        projectedPreconditioner, constraints, tolerance, 0, quiet), ...
        'BLOPEX:lobpcg:PreconditionerSingularOnConstraints');
    warningState = warning('off', 'BLOPEX:lobpcg:PreconditionerSingularOnConstraints');
    warningCleanup = onCleanup(@() warning(warningState));
    [vectors, values, flag] = lobpcg(initialVectors, operatorA, [], ...
        projectedPreconditioner, constraints, C.standardTolerance, 80, C.quiet);
    assert(flag == 0);
    assert_close(sort(values(:)), exactValues(1:m), 1e-8);
    assertResidualNormsWithinTolerance(operatorA, [], constraints, ...
        vectors, values, C.standardTolerance);
    clear warningCleanup
end

function output = mask_rows(keep, input)
    output = bsxfun(@times, keep, input);
end

function test_final_gram_not_positive_definite
    % lobpcg_test_flaky_b is 2*I but -2*I on its second call, which with
    % maxIterations = 0 is the final Rayleigh-Ritz step: X'*B*X is then not
    % positive definite, so that step is skipped and failureFlag = 1.
    [initialVectors, operatorA] = makeProblemData();
    tolerance = C.standardTolerance;
    quiet = C.quiet;
    lobpcg_test_flaky_b('reset');
    assertWarningId(@() lobpcg(initialVectors, operatorA, 'lobpcg_test_flaky_b', ...
        tolerance, 0, quiet), 'BLOPEX:lobpcg:GramNotPositiveDefinite');
    warningState = warning('off', 'BLOPEX:lobpcg:GramNotPositiveDefinite');
    warningCleanup = onCleanup(@() warning(warningState));
    lobpcg_test_flaky_b('reset');
    [vectors, values, flag, lambdaHistory] = lobpcg(initialVectors, operatorA, ...
        'lobpcg_test_flaky_b', C.standardTolerance, 0, C.quiet);
    assert(flag == 1);
    assert(all(isfinite(values)) && all(isfinite(vectors(:))));
    assert(isequal(lambdaHistory(:, end), lambdaHistory(:, 1)));
    clear warningCleanup
end

function test_gram_not_positive_definite_restart_and_stop
    % Fault injection: lobpcg_fault, a copy of lobpcg.m, calls a private chol
    % that reports failure on the calls chosen by lobpcg_fault_counter. For
    % diag(1:30) and two vectors, call 6 factors the [X R P] Gram matrix of
    % step 2, and call 7 the [X R] Gram matrix that replaces it.
    faultFolder = tempname;
    assert(mkdir(faultFolder) && mkdir(fullfile(faultFolder, 'private')), ...
        'Unable to create the fault-injection folder.');
    source = fileread(fullfile(lobpcgFolder, 'lobpcg.m'));
    source = regexprep(source, 'lobpcg\(blockVectorX,operatorA,varargin\)', ...
        'lobpcg_fault(blockVectorX,operatorA,varargin)', 'once');
    write_helper(fullfile(faultFolder, 'lobpcg_fault.m'), source);
    write_helper(fullfile(faultFolder, 'lobpcg_fault_counter.m'), sprintf([ ...
        'function fail = lobpcg_fault_counter(command, failAt)\n', ...
        '%% ''reset'' selects the chol calls to fail; ''next'' counts a call\n', ...
        'persistent calls failing\n', ...
        'if strcmp(command, ''reset'')\n', ...
        '    calls = 0;\n', ...
        '    failing = failAt;\n', ...
        '    fail = false;\n', ...
        'else\n', ...
        '    calls = calls + 1;\n', ...
        '    fail = any(calls == failing);\n', ...
        'end\n', ...
        'end\n']));
    write_helper(fullfile(faultFolder, 'private', 'chol.m'), sprintf([ ...
        'function [R, p] = chol(A, varargin)\n', ...
        '[R, p] = builtin(''chol'', A, varargin{:});\n', ...
        'if lobpcg_fault_counter(''next'')\n', ...
        '    p = 1;\n', ...
        'end\n', ...
        'end\n']));
    warningState = warning;
    if exist('OCTAVE_VERSION', 'builtin') ~= 0
        warning('off', 'Octave:shadowed-function');
    else
        warning('off', 'MATLAB:dispatcher:nameConflict');
    end
    addpath(faultFolder);
    folderCleanup = onCleanup(@() remove_fault_folder(faultFolder, warningState));
    rehash;
    [initialVectors, operatorA] = makeProblemData();
    tolerance = C.standardTolerance;
    maxIterations = C.standardMaxIterations;
    quiet = C.quiet;
    % The [X R P] Gram matrix fails: the step is redone without P.
    lobpcg_fault_counter('reset', 6);
    output = captureSolverOutput(@() lobpcg_fault(initialVectors, operatorA, ...
        tolerance, maxIterations, 1));
    assert(has_substring(output, 'Gram matrix is not finite or not positive definite'));
    lobpcg_fault_counter('reset', 6);
    [~, values, flag] = lobpcg_fault(initialVectors, operatorA, ...
        C.standardTolerance, C.standardMaxIterations, C.quiet);
    assert(flag == 0);
    assert_close(values, C.smallestEigenvalues, C.valueComparisonTolerance);
    % The [X R] Gram matrix fails too: the iterations stop after one step.
    lobpcg_fault_counter('reset', [6, 7]);
    assertWarningId(@() lobpcg_fault(initialVectors, operatorA, ...
        tolerance, maxIterations, quiet), 'BLOPEX:lobpcg:GramNotPositiveDefinite');
    warning('off', 'BLOPEX:lobpcg:GramNotPositiveDefinite');
    lobpcg_fault_counter('reset', [6, 7]);
    [~, ~, flag, lambdaHistory] = lobpcg_fault(initialVectors, operatorA, ...
        C.standardTolerance, C.standardMaxIterations, C.quiet);
    assert(flag == 1);
    assert(size(lambdaHistory, 2) == 3);
    clear folderCleanup
end

function test_non_finite_gram_matrices
    % lobpcg_test_nan_a is diag(1:n) but returns NaN on a chosen call. Call 3
    % is A*R of step 2: the [X R P] and then the [X R] Gram matrices are not
    % finite, so the iterations stop after one step, as when they are not
    % positive definite, rather than eig failing on NaN.
    [initialVectors, ~] = makeProblemData();
    tolerance = C.standardTolerance;
    maxIterations = C.standardMaxIterations;
    quiet = C.quiet;
    % Call 1 is A*X of the initial step, with nothing to fall back on.
    lobpcg_test_nan_a('reset', 1);
    expect_error(@() lobpcg(initialVectors, 'lobpcg_test_nan_a', ...
        tolerance, maxIterations, quiet), 'BLOPEX:lobpcg:InitialGramNotFinite');
    lobpcg_test_nan_a('reset', 3);
    assertWarningId(@() lobpcg(initialVectors, 'lobpcg_test_nan_a', ...
        tolerance, maxIterations, quiet), 'BLOPEX:lobpcg:GramNotPositiveDefinite');
    % Call 2 is A*X of the final step for maxIterations = 0, which is skipped.
    lobpcg_test_nan_a('reset', 2);
    assertWarningId(@() lobpcg(initialVectors, 'lobpcg_test_nan_a', ...
        tolerance, 0, quiet), 'BLOPEX:lobpcg:GramNotPositiveDefinite');
    warningState = warning('off', 'BLOPEX:lobpcg:GramNotPositiveDefinite');
    warningCleanup = onCleanup(@() warning(warningState));
    lobpcg_test_nan_a('reset', 3);
    [vectors, values, flag, lambdaHistory] = lobpcg(initialVectors, ...
        'lobpcg_test_nan_a', C.standardTolerance, C.standardMaxIterations, C.quiet);
    assert(flag == 1);
    assert(size(lambdaHistory, 2) == 3);
    assert(all(isfinite(values)) && all(isfinite(vectors(:))));
    lobpcg_test_nan_a('reset', 2);
    [~, ~, flag, lambdaHistory, residualHistory] = lobpcg(initialVectors, ...
        'lobpcg_test_nan_a', C.standardTolerance, 0, C.quiet);
    assert(flag == 1);
    assert(isequal(lambdaHistory(:, end), lambdaHistory(:, 1)));
    assert(all(isnan(residualHistory(:, end))));
    clear warningCleanup
end

function test_failure_flag_matches_final_residuals
    % As SciPy warns, failureFlag tells if any residual norm of the returned
    % eigenpairs, the last column of residualNormsHistory, exceeds the
    % tolerance, whether or not the iterations converged.
    [initialVectors, operatorA] = makeProblemData();
    e = ones(C.matrixSize, 1);
    operatorB = full(spdiags([e / 6, 4 * e / 6, e / 6], -1:1, ...
        C.matrixSize, C.matrixSize));
    constraints = [e, linspace(-1, 1, C.matrixSize)'];
    preconditioner = @(x) operatorA \ x;
    cases = {{C.standardTolerance, C.standardMaxIterations}, ...
        {C.strictTolerance, C.shortMaxIterations}, ...
        {C.standardTolerance, 3}, ...
        {operatorB, constraints, C.standardTolerance, C.standardMaxIterations}, ...
        {operatorB, constraints, C.standardTolerance, 2}, ...
        {[], preconditioner, C.standardTolerance, 4}};
    flags = zeros(1, numel(cases));
    for caseIndex = 1:numel(cases)
        caseInputs = cases{caseIndex};
        [~, ~, flags(caseIndex), ~, residualHistory] = lobpcg(initialVectors, ...
            operatorA, caseInputs{:}, C.quiet);
        assert(flags(caseIndex) == any(residualHistory(:, end) > caseInputs{end - 1}), ...
            'failureFlag disagrees with the final residual norms in case %d.', caseIndex);
    end
    assert(any(flags == 0) && any(flags == 1));
end

function test_ill_conditioned_constraints
    % Nearly dependent constraints, with condition number about 3e6 after
    % scaling: one Cholesky QR left Q_C far from orthonormal, and the
    % iterations stagnated at wrong eigenvalues; the second pass fixes it.
    [initialVectors, operatorA] = makeProblemData();
    n = C.matrixSize;
    e = ones(n, 1);
    operatorB = full(spdiags([e / 6, 4 * e / 6, e / 6], -1:1, n, n));
    constraints = [e, e + 1e-6 * linspace(-1, 1, n)'];
    % The exact span of the constraints: the difference of their columns is
    % computed exactly, while their rounding moves the span by eps/1e-6
    exactY = [e, constraints(:, 2) - e];
    nullBasis = null(exactY');
    expected = sort(eig(nullBasis' * operatorA * nullBasis));
    [vectors, values, flag] = lobpcg(initialVectors, operatorA, constraints, ...
        C.standardTolerance, C.standardMaxIterations, C.quiet);
    assert(flag == 0);
    assert_close(sort(values), expected(1:C.blockSize), 1e-8);
    assert(norm(orth(exactY)' * vectors) <= 1e-9);
    % With operatorB, Y'*B*Y has condition number about 1e13, but Y is also
    % B-orthonormalized twice, so the projections solve nothing with it.
    nullBasis = null((operatorB * exactY)');
    expected = sort(real(eig(nullBasis' * operatorA * nullBasis, ...
        nullBasis' * operatorB * nullBasis)));
    [vectors, values, flag] = lobpcg(initialVectors, operatorA, operatorB, ...
        constraints, C.standardTolerance, C.standardMaxIterations, C.quiet);
    assert(flag == 0);
    assert_close(sort(values), expected(1:C.blockSize), 1e-8);
    assert(norm(exactY' * operatorB * vectors) <= 1e-12 * norm(exactY));
end

function test_operator_output_size
    % Function operators must return arrays of the size of their inputs.
    [initialVectors, operatorA] = makeProblemData();
    tolerance = C.standardTolerance;
    maxIterations = C.standardMaxIterations;
    quiet = C.quiet;
    truncate = @(x) x(1:end - 1, :);
    expect_error(@() lobpcg(initialVectors, truncate, tolerance, ...
        maxIterations, quiet), 'BLOPEX:lobpcg:OperatorOutputSize');
    expect_error(@() lobpcg(initialVectors, operatorA, truncate, tolerance, ...
        maxIterations, quiet), 'BLOPEX:lobpcg:OperatorOutputSize');
    constraints = eye(C.matrixSize, 2);
    expect_error(@() lobpcg(initialVectors, operatorA, [], truncate, ...
        constraints, tolerance, maxIterations, quiet), ...
        'BLOPEX:lobpcg:OperatorOutputSize');
end

function remove_fault_folder(faultFolder, warningState)
    rmpath(faultFolder);
    warning(warningState);
    if exist(faultFolder, 'dir')
        rmdir(faultFolder, 's');
    end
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
    residualNorms = residual_norms(operatorA, operatorB, constraints, ...
        eigenvectors, eigenvalues);
    assert(all(residualNorms <= tolerance), ...
        'Expected residual 2-norms <= %.3e, got max %.3e.', ...
        tolerance, max(residualNorms));
end

function residualNorms = residual_norms(operatorA, operatorB, ...
        constraints, eigenvectors, eigenvalues)
    % Column 2-norms of A*x - lambda*B*x, projected orthogonally onto the
    % complement of B*constraints (or constraints if B = I), as in lobpcg.
    if isempty(operatorB)
        residuals = operatorA * eigenvectors - ...
            bsxfun(@times, eigenvectors, eigenvalues');
        constraintSpace = constraints;
    else
        operatorBVectors = operatorB * eigenvectors;
        residuals = operatorA * eigenvectors - ...
            bsxfun(@times, operatorBVectors, eigenvalues');
        if isempty(constraints)
            constraintSpace = [];
        else
            constraintSpace = operatorB * constraints;
        end
    end
    if ~isempty(constraintSpace)
        [orthoBasis, ~] = qr(constraintSpace, 0);
        for pass = 1:2
            residuals = residuals - orthoBasis * (orthoBasis' * residuals);
        end
    end
    residualNorms = sqrt(sum(abs(residuals).^2, 1))';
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

function [values, failureFlag, warningId] = run_recording_last_warning( ...
        initialVectors, operatorA, tolerance, maxIterations)
    % The sorted eigenvalues, failureFlag, and the identifier of the last
    % warning of one lobpcg run; the caller's lastwarn state is preserved.
    warningState = warning;
    [previousWarningMessage, previousWarningId] = lastwarn;
    cleanup = onCleanup(@() restore_warning_state(warningState, ...
        previousWarningMessage, previousWarningId));
    if exist('OCTAVE_VERSION', 'builtin') ~= 0
        mean(1);
    end
    lastwarn('', '');
    [~, values, failureFlag] = lobpcg(initialVectors, operatorA, ...
        tolerance, maxIterations, C.quiet);
    [~, warningId] = lastwarn;
    values = sort(real(values(:)));
    clear cleanup
end

function [vectors, values, failureFlag, warningId] = ...
        run_constrained_recording_last_warning(initialVectors, operatorA, ...
        operatorB, constraints, tolerance, maxIterations)
    % As run_recording_last_warning, with constraints, and operatorB unless
    % it is empty; also returns the eigenvectors, in the order of values.
    warningState = warning;
    [previousWarningMessage, previousWarningId] = lastwarn;
    cleanup = onCleanup(@() restore_warning_state(warningState, ...
        previousWarningMessage, previousWarningId));
    if exist('OCTAVE_VERSION', 'builtin') ~= 0
        mean(1);
    end
    lastwarn('', '');
    if isempty(operatorB)
        [vectors, values, failureFlag] = lobpcg(initialVectors, operatorA, ...
            constraints, tolerance, maxIterations, C.quiet);
    else
        [vectors, values, failureFlag] = lobpcg(initialVectors, operatorA, ...
            operatorB, constraints, tolerance, maxIterations, C.quiet);
    end
    [~, warningId] = lastwarn;
    [values, order] = sort(real(values(:)));
    vectors = vectors(:, order);
    clear cleanup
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
