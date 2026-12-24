function [blockVectorX,lambda,varargout] = ...
    lobpcg(blockVectorX,operatorA,varargin)
%LOBPCG solves Hermitian partial eigenproblems using preconditioning
%
% [blockVectorX,lambda]=lobpcg(blockVectorX,operatorA)
%
% outputs the array of algebraic smallest eigenvalues lambda and
% corresponding matrix of ortho-normalized eigenvectors blockVectorX of the
% Hermitian (full or sparse) operator operatorA using input matrix
% blockVectorX as an initial guess, without preconditioning, somewhat
% similar to
%
% opts.issym=1;opts.isreal=1;K=size(blockVectorX,2);
% [blockVectorX,lambda]=eigs(operatorA,K,'SR',opts);
%
% for real symmetric operator operatorA, or
%
% K=size(blockVectorX,2);[blockVectorX,lambda]=eigs(operatorA,K,'SR');
% for Hermitian operator operatorA.
%
% [blockVectorX,lambda,failureFlag]=lobpcg(blockVectorX,operatorA)
% also returns a convergence flag: failureFlag is 1 if any residual norm
% of the returned eigenpairs exceeds residualTolerance, when SciPy's
% lobpcg warns that the tolerance is not reached, or if the final
% Rayleigh-Ritz step is skipped, and 0 otherwise.
%
% [blockVectorX,lambda,failureFlag,lambdaHistory,residualNormsHistory]=...
% lobpcg(blockVectorX,'operatorA','operatorB','operatorT',blockVectorY,...
% residualTolerance,maxIterations,verbosityLevel);
%
% computes smallest eigenvalues lambda and corresponding eigenvectors
% blockVectorX of the generalized eigenproblem Ax=lambda Bx, where
% Hermitian operators operatorA and operatorB are given as functions, as
% well as a preconditioner, operatorT. The operators operatorB and
% operatorT must be in addition POSITIVE DEFINITE. To compute the largest
% eigenpairs of operatorA, simply apply the code to operatorA multiplied by
% -1. The code does not involve ANY matrix factorizations of operatorA and
% operatorB, thus, e.g., it preserves the sparsity and the structure of
% operatorA and operatorB.
%
% residualTolerance and maxIterations control tolerance and max number of
% steps, and verbosityLevel = 0, 1, or 2 controls the amount of printed
% info. lambdaHistory and residualNormsHistory have one column per
% Rayleigh-Ritz step (the initial one, one per iteration, and the final
% postprocessing), holding the Ritz values and the 2-norms of the
% residuals of the Ritz vectors, so lambdaHistory(:,end) = lambda and
% residualNormsHistory(:,end) are the residual norms of the returned
% blockVectorX; there are at most maxIterations+2 columns. SciPy's lobpcg
% returns histories of the same form, but ending with its best iterate
% rather than the last one.
%
% Required input:
%  * blockVectorX (class numeric) - initial approximation to eigenvectors,
%    full or sparse matrix n-by-blockSize. blockVectorX must be full rank.
%  * operatorA (class numeric, char, or function_handle) - the main operator
%    of the eigenproblem, can be a matrix, a function name, or handle
%
% Optional function input:
%   * operatorB (class numeric, char, or function_handle) - the second
%     operator, if solving a generalized eigenproblem, can be a matrix,
%      a function name, or handle; by default if empty, operatorB=I.
%   * operatorT  (class char or function_handle) - the preconditioner,
%     by default operatorT(blockVectorX)=blockVectorX.
%
% Optional constraints input:
%   blockVectorY (class numeric) - a full or sparse n-by-sizeY matrix of
%   constraints, where sizeY < n. blockVectorY must be full rank.
%   The iterations will be performed in the (operatorB-)
%   orthogonal complement of the column-space of blockVectorY.
%   The residuals are projected orthogonally onto the orthogonal
%   complement of the column-space of operatorB*blockVectorY, so that they
%   vanish at the constrained eigenpairs; residualTolerance and
%   residualNormsHistory refer to these projected residuals.
%
% Optional scalar input parameters:
%   * residualTolerance (class numeric) - tolerance, by default,
%     residualTolerance = n*sqrt(eps(class(blockVectorX))).
%   * maxIterations - max number of iterations, by default,
%     maxIterations = min(n,20).
%   * verbosityLevel - either 0 (no info), 1, or 2 (with pictures);
%     by default, verbosityLevel = 0.
%
% Required output: blockVectorX and lambda (both class numeric) are
% computed blockSize eigenpairs, where blockSize=size(blockVectorX,2)
% for the initial guess blockVectorX if it is full rank.
%
% Optional output: failureFlag (0 or 1), lambdaHistory (class numeric)
% and residualNormsHistory (class numeric) are described above.
%
% Functions operatorA(blockVectorX), operatorB(blockVectorX) and
% operatorT(blockVectorX) must support blockVectorX being a matrix, not
% just a column vector.
%
% Every iteration involves one application of operatorA and operatorB, and
% one of operatorT.
%
% Main memory requirements: 6 (9 if isempty(operatorB)=0) matrices of the
% same size as blockVectorX, 2 (3 if isempty(operatorB)=0) matrices of the
% same size as blockVectorY (if present), one more if operatorT is also
% given, and two square matrices of the size 3*blockSize.
%
% In all examples below, we use the Laplacian operator in a 20x20 square
% with the mesh size 1 which can be generated in MATLAB by running
% A = delsq(numgrid('S',21)); n=size(A,1);
% or in MATLAB and Octave by
% [~,~,A] = laplacian([19,19]); n=size(A,1);
% see http://www.mathworks.com/matlabcentral/fileexchange/27279
%
% The following Example:
%
% [blockVectorX,lambda,failureFlag]=lobpcg(randn(n,8),A,1e-5,50,2);
%
% attempts to compute 8 first eigenpairs without preconditioning,
% but not all eigenpairs converge after 50 steps, so failureFlag=1.
%
% The next Example:
%
% blockVectorY=[];lambda_all=[];
% for j=1:4
%   [blockVectorX,lambda]=...
%                    lobpcg(randn(n,2),A,blockVectorY,1e-5,200,2);
%   blockVectorY=[blockVectorY,blockVectorX];
%   lambda_all=[lambda_all' lambda']'; pause;
% end
%
% attempts to compute the same 8 eigenpairs by calling the code 4 times
% with blockSize=2 using orthogonalization to the previously found
% eigenvectors.
%
% The following Example:
%
% L=ichol(A,struct('michol','on')); precfun = @(x)L'\(L\x);
% [blockVectorX,lambda,failureFlag]=lobpcg(randn(n,8),A,[],@(x)precfun(x),1e-5,60,2);
%
% computes the same eigenpairs in less than 25 steps, so that failureFlag=0
% using the preconditioner function "precfun", defined inline. If "precfun"
% is defined as a MATLAB function in a file, the function handle
% @(x)precfun(x) can be equivalently replaced by the function name 'precfun'
% Running
%
% [blockVectorX,lambda,failureFlag]=...
%          lobpcg(randn(n,8),A,speye(n),@(x)precfun(x),1e-5,50,2);
%
% produces similar answers, but is somewhat slower and needs more memory as
% technically a generalized eigenproblem with B=I is solved here.
%
% The following Example for a mostly diagonally dominant sparse matrix A
% demonstrates different types of preconditioning, compared to the standard
% use of the main diagonal of A:
%
% clear all; close all;
% n = 1000; M = spdiags([1:n]',0,n,n); precfun=@(x)M\x;
% A=M+sprandsym(n,.1); Xini=randn(n,5); maxiter=15; tol=1e-5;
% [~,~,~,~,rnp]=lobpcg(Xini,A,tol,maxiter,1);
% [~,~,~,~,r]=lobpcg(Xini,A,[],@(x)precfun(x),tol,maxiter,1);
% subplot(2,2,1), semilogy(r'); hold on; semilogy(rnp',':>');
% title('No preconditioning (top)'); axis tight;
% M(1,2) = 2; precfun=@(x)M\x; % M is no longer symmetric
% [~,~,~,~,rns]=lobpcg(Xini,A,[],@(x)precfun(x),tol,maxiter,1);
% subplot(2,2,2),  semilogy(r'); hold on; semilogy(rns','--s');
% title('Nonsymmetric preconditioning (square)'); axis tight;
% M(1,2) = 0; precfun=@(x)M\(x+10*sin(x)); % nonlinear preconditioning
% [~,~,~,~,rnl]=lobpcg(Xini,A,[],@(x)precfun(x),tol,maxiter,1);
% subplot(2,2,3),  semilogy(r'); hold on; semilogy(rnl','-.*');
% title('Nonlinear preconditioning (star)'); axis tight;
% M=abs(M-3.5*speye(n,n)); precfun=@(x)M\x;
% [~,~,~,~,rs]=lobpcg(Xini,A,[],@(x)precfun(x),tol,maxiter,1);
% subplot(2,2,4),  semilogy(r'); hold on; semilogy(rs','-d');
% title('Selective preconditioning (diamond)'); axis tight;
%
% Revision 4.16 adds support for distributed or codistributed arrays
% available in MATLAB Parallel Computing Toolbox, e.g.,
%
% A = codistributed(diag(1:100)); B = codistributed(diag(101:200));
% [blockVectorX,lambda]=lobpcg(randn(100,2),A,B,1e-5,5,2)
%
% Revision 4.17 adds support for single precision, e.g.,
% A = diag(1:100); B = single(diag(101:200));
% [blockVectorX,lambda]=lobpcg(randn(100,2),A,B,1e-5,15,2);
% A = diag(1:100); B = diag(101:200);
% [blockVectorX,lambda]=lobpcg(randn(100,2,'single'),A,B,1e-5,15,2);
%
% Revision 4.18 removes the check for the size of operatorA apparently
% not working for function handles
%
% Revision 4.19 fixes a crash after an ill-conditioned Gram matrix on
% restart and bugs in the support for distributed and codistributed
% arrays, in the switch to explicit Gram matrices, and in the parsing of
% extra function inputs; the default tolerance now depends on the class
% of blockVectorX. Constraints now work also when blockVectorY does not
% span an invariant subspace (of eigenvectors): the residuals are
% projected as described above, the preconditioner is projected
% symmetrically, and the iterates are re-projected against drift.
% lambdaHistory and residualNormsHistory now have one column per
% Rayleigh-Ritz step, as described above; earlier revisions dropped the
% last columns, e.g., residualNormsHistory was empty for maxIterations=1.
% The last iterate is also checked for convergence. failureFlag is now set
% from the residual norms of the returned eigenpairs, as SciPy warns, also
% when the iterations stop with all the eigenpairs converged, since soft
% locking or the final Rayleigh-Ritz step may move their residual norms
% above the tolerance. The Rayleigh-Ritz steps now factor the Gram matrix
% with chol and sort the Ritz values, as LAPACK sygv inside eigh in
% SciPy, instead of calling eig(gramA,gramB), which silently switches to
% QZ if the Gram matrix is not positive definite; such a step, or one
% with non-finite Gram matrices, is redone without the directions P, as
% in SciPy, and the iterations stop if that fails too. Once the Gram
% matrices are computed explicitly near convergence, they stay explicit,
% as in SciPy; the switch is relative to the Ritz values if they exceed 1,
% and the restart thresholds depend on the precision. The constraints
% are orthonormalized by Cholesky QR twice, and B-orthonormalized so if
% operatorB is given, which keeps the projections accurate also if the
% constraints are ill-conditioned. Invalid maxIterations,
% residualTolerance and verbosityLevel are rejected, integer inputs are
% converted to double, and operator outputs of a wrong size are reported.
% The directions P are dropped once P'*(A*P) or P'*(B*P), with A*P and
% B*P updated by the recurrence, is not Hermitian, which past stagnation
% kept the Rayleigh-Ritz step from giving Ritz values below the exact ones.
% If the residuals are not full rank, A*X and B*X are recomputed, and the
% residuals from them. If these are still numerically dependent, also by
% the rcond of their Cholesky factor, the iterations go on with the
% independent directions of the residuals, and stop only if none is left;
% dependent directions P are reduced in the same way.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% This main function LOBPCG is a version of
% the preconditioned conjugate gradient method (Algorithm 5.1) described in
% A. V. Knyazev, Toward the Optimal Preconditioned Eigensolver:
% Locally Optimal Block Preconditioned Conjugate Gradient Method,
% SIAM Journal on Scientific Computing 23 (2001), no. 2, pp. 517-541.
% http://dx.doi.org/10.1137/S1064827500366124
%
% Known bugs/features:
%
% - an excessively small requested tolerance may result in often restarts
% and instability. The code is not written to produce an eps-level
% accuracy! Use common sense.
%
% - the code may be very sensitive to the number of eigenpairs computed,
% if there is a cluster of eigenvalues not completely included, cf.
%
% operatorA=diag([1 1.99 2:99]);
% [blockVectorX,lambda]=lobpcg(randn(100,1),operatorA,1e-10,80,2);
% [blockVectorX,lambda]=lobpcg(randn(100,2),operatorA,1e-10,80,2);
% [blockVectorX,lambda]=lobpcg(randn(100,3),operatorA,1e-10,80,2);
%
% - using a nonsymmetric preconditioner is possible, but may be unstable
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% The main distribution site:
% https://github.com/lobpcg/blopex
%
% A C-version of this code is a part of the
% https://github.com/lobpcg/blopex
% package and is directly available, e.g., in SLEPc and HYPRE.
%
% A python version of this code is in
% https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.lobpcg.html
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   License:  MIT / Apache-2.0
%   Copyright (c) 2000-2026 A.V. Knyazev, Andrew.Knyazev@ucdenver.edu
%   $Revision: 4.19 $  $Date: 16-December-2026
%   This bug-fixing revision is tested in GNU Octave Version: 10.2.0 and
%   MATLAB with Parallel Computing Toolbox 26.2 (R2026b), but is
%   expected to work on any post 2008 MATLAB and Octave.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Begin
% Function gather defined to be identity if nonexistent, before 2016a
if exist('gather', 'file') == 2 || exist('gather', 'builtin') == 5
    mygather=@(x)gather(x);
else
    mygather=@(x)x;
end
%Initial settings
if nargin < 2
    error('BLOPEX:lobpcg:NotEnoughInputs',...
        ['There must be at least 2 input arguments: ',...
        'blockVectorX and operatorA']);
end
if nargin > 8
    warning('BLOPEX:lobpcg:TooManyInputs',...
        ['There must be at most 8 input arguments ',...
        'unless arguments are passed to a function']);
end
if ~isnumeric(blockVectorX)
    error('BLOPEX:lobpcg:FirstInputNotNumeric',...
        'The first input argument blockVectorX must be numeric');
end
if ~isfloat(blockVectorX)
    warning('BLOPEX:lobpcg:FirstInputNotFloat',...
        'blockVectorX of class %s is converted to double.',class(blockVectorX));
    blockVectorX = double(blockVectorX);
end
[n,blockSize]=size(blockVectorX);
if blockSize > n
    error('BLOPEX:lobpcg:FirstInputFat',...
        'The first input argument blockVectorX must be tall, not fat');
end
if n < 6
    error('BLOPEX:lobpcg:MatrixTooSmall',...
        'The code does not work for matrices of small sizes');
end
count_string = 0;
operatorT = [];
operatorB = [];
residualTolerance = [];
maxIterations = [];
verbosityLevel = [];
blockVectorY = []; sizeY = 0;
if isa(operatorA, 'string') && isscalar(operatorA)
    operatorA = char(operatorA);
end
for j = 1:nargin-2
    if isa(varargin{j}, 'string') && isscalar(varargin{j})
        varargin{j} = char(varargin{j}); %a function name, not a scalar
    end
    if isequal(size(varargin{j}),[n,n])
        if isempty(operatorB)
            operatorB = varargin{j};
        else
            error('BLOPEX:lobpcg:TooManyMatrixInputs',...
                ['Too many matrix input arguments. ',...
                'Preconditioner operatorT must be an M-function']);
        end
    elseif isequal(size(varargin{j},1),n) && size(varargin{j},2) < n
        if isempty(blockVectorY)
            blockVectorY = varargin{j};
            sizeY=size(blockVectorY,2);
        else
            error('BLOPEX:lobpcg:WrongConstraintsFormat',...
                'Something wrong with blockVectorY input argument');
        end
    elseif (ischar(varargin{j}) && ~isempty(varargin{j})) || ...
            isa(varargin{j},'function_handle') %'' and "" act as []
        if count_string == 0
            if isempty(operatorB)
                operatorB = varargin{j};
                count_string = count_string + 1;
            else
                operatorT = varargin{j};
                count_string = count_string + 2;
            end
        elseif count_string == 1
            operatorT = varargin{j};
            count_string = count_string + 1;
        else
            warning('BLOPEX:lobpcg:TooManyStringFunctionHandleInputs',...
                'Too many string or FunctionHandle input arguments');
        end
    elseif max(size(varargin{j})) == 1
        if isempty(residualTolerance)
            residualTolerance = varargin{j};
        elseif isempty(maxIterations)
            maxIterations = varargin{j};
        elseif isempty(verbosityLevel)
            verbosityLevel = varargin{j};
        else
            warning('BLOPEX:lobpcg:TooManyScalarInputs',...
                'Too many scalar parameters, need only three');
        end
    elseif isempty(varargin{j})
        if isempty(operatorB)
            count_string = count_string + 1;
        elseif ~isempty(operatorT)
            count_string = count_string + 1;
        elseif ~isempty(blockVectorY)
            error('BLOPEX:lobpcg:UnrecognizedEmptyInput',...
                ['Unrecognized empty input argument number ' int2str(j+2)]);
        end
    else
        error('BLOPEX:lobpcg:UnrecognizedInput',...
            ['Input argument number ' int2str(j+2) ' not recognized.']);
    end
end
if ~isempty(verbosityLevel) && ~((isnumeric(verbosityLevel) || ...
        islogical(verbosityLevel)) && isreal(verbosityLevel) && ...
        isfinite(verbosityLevel) && verbosityLevel >= 0)
    error('BLOPEX:lobpcg:InvalidVerbosityLevel',...
        'verbosityLevel must be 0, 1, or 2.');
end
if ~isempty(blockVectorY) && ~isfloat(blockVectorY)
    warning('BLOPEX:lobpcg:ConstraintsNotFloat',...
        'blockVectorY of class %s is converted to double.',class(blockVectorY));
    blockVectorY = double(blockVectorY);
end
if isnumeric(operatorA) && ~isfloat(operatorA)
    warning('BLOPEX:lobpcg:OperatorNotFloat',...
        'operatorA of class %s is converted to double.',class(operatorA));
    operatorA = double(operatorA);
end
if isnumeric(operatorB) && ~isfloat(operatorB)
    warning('BLOPEX:lobpcg:OperatorNotFloat',...
        'operatorB of class %s is converted to double.',class(operatorB));
    operatorB = double(operatorB);
end
blockVectorX = mygather(blockVectorX);
blockVectorY = mygather(blockVectorY);
if verbosityLevel
    if issparse(blockVectorX)
        fprintf(['The sparse initial guess with %i rows '...
            'and %i columns is detected  \n'],n,blockSize);
    else
        fprintf(['The full initial guess with %i rows '...
            'and %i columns is detected  \n'],n,blockSize);
    end
    if ischar(operatorA)
        fprintf('The main operator is detected as an M-function %s \n',...
            operatorA);
    elseif isa(operatorA,'function_handle')
        fprintf('The main operator is detected as an M-function %s \n',...
            func2str(operatorA));
    elseif issparse(operatorA)
        fprintf('The main operator is detected as a sparse matrix \n');
    else
        fprintf('The main operator is detected as a full matrix \n');
    end
    if isempty(operatorB)
        fprintf('Solving standard eigenvalue problem, not generalized \n');
    elseif ischar(operatorB)
        fprintf(['The second operator of the generalized eigenproblem \n'...
            'is detected as an M-function %s \n'],operatorB);
    elseif isa(operatorB,'function_handle')
        fprintf(['The second operator of the generalized eigenproblem \n'...
            'is detected as an M-function %s \n'],func2str(operatorB));
    elseif issparse(operatorB)
        fprintf(['The second operator of the generalized ',...
            'eigenproblem \n is detected as a sparse matrix \n']);
    else
        fprintf(['The second operator of the generalized ',...
            'eigenproblem \n is detected as a full matrix \n']);
    end
    if isempty(operatorT)
        fprintf('No preconditioner is detected \n');
    elseif ischar(operatorT)
        fprintf('The preconditioner is detected as an M-function %s \n',...
            operatorT);
    elseif isa(operatorT,'function_handle')
        fprintf('The preconditioner is detected as an M-function %s \n',...
            func2str(operatorT));
    end
    if isempty(blockVectorY)
        fprintf('No matrix of constraints is detected \n')
    elseif issparse(blockVectorY)
        fprintf('The sparse matrix of %i constraints is detected \n',sizeY);
    else
        fprintf('The full matrix of %i constraints is detected \n',sizeY);
    end
    if ~isempty(blockVectorY) && issparse(blockVectorY) ~= issparse(blockVectorX)
        warning('BLOPEX:lobpcg:SparsityInconsistent',...
            ['The sparsity formats of the initial guess and ',...
            'the constraints are inconsistent']);
    end
end
% Set defaults
if isempty(residualTolerance)
    residualTolerance = sqrt(eps(class(blockVectorX)))*n;
end
if isempty(maxIterations)
    maxIterations = min(n,20);
end
if isempty(verbosityLevel)
    verbosityLevel = 0;
end
if ~(isnumeric(residualTolerance) && isreal(residualTolerance) && ...
        residualTolerance >= 0)
    error('BLOPEX:lobpcg:InvalidResidualTolerance',...
        'residualTolerance must be a nonnegative number.');
end
if ~(isnumeric(maxIterations) && isreal(maxIterations) && ...
        maxIterations >= 0 && isfinite(maxIterations) && ...
        maxIterations == fix(maxIterations))
    error('BLOPEX:lobpcg:InvalidMaxIterations',...
        'maxIterations must be a nonnegative integer.');
end
if verbosityLevel
    fprintf('Tolerance %e and maximum number of iterations %i \n',...
        residualTolerance,maxIterations)
end
%constraints preprocessing
% Constraint subspace is S = {x : Y'*B*x = 0} = C^\perp where C = B*Y (or Y).
% Primal vectors X are projected B-orthogonally onto S via P_B.
% Dual residuals R = A*X - B*X*diag(lambda) are projected orthogonally onto
% C^\perp via P_C = I - Q_C*Q_C', so R_proj = 0 exactly at constrained
% eigenpairs (even when span(Y) is not (A,B)-invariant).
% When operatorT is supplied, the symmetric Schur-complement projected
% preconditioner P_T * T * P_T' is applied to R_proj, preserving S and
% vanishing identically at constrained eigenpairs.
hasConstraints = ~isempty(blockVectorY);
if hasConstraints
    colNormsY = mygather(full(sqrt(sum(conj(blockVectorY) .* blockVectorY, 1))));
    if any(colNormsY == 0) || any(~isfinite(colNormsY))
        error('BLOPEX:lobpcg:ConstraintsNotFullRank',...
            'The constraint matrix blockVectorY is not full rank.');
    end
    if issparse(blockVectorY) && isa(colNormsY, 'double')
        blockVectorY = blockVectorY * spdiags(1 ./ colNormsY(:), 0, sizeY, sizeY);
    else
        blockVectorY = bsxfun(@rdivide, blockVectorY, colNormsY);
    end

    if isempty(operatorB)
        blockVectorBY = blockVectorY;
    else
        if isnumeric(operatorB) && isa(operatorB, 'single') && ...
                ~issparse(operatorB) && issparse(blockVectorY)
            blockVectorY = full(blockVectorY);
        end
        if isnumeric(operatorB)
            blockVectorBY = mygather(operatorB*blockVectorY);
        else
            blockVectorBY = mygather(feval(operatorB,blockVectorY));
        end
        check_output_size(blockVectorBY, size(blockVectorY), 'operatorB');
        % B-orthonormalize Y by Cholesky QR twice, as Q_C below, so that
        % Y'*B*Y = I: the B-orthogonal projections then need no solves with
        % Y'*B*Y, whose condition number is about cond(Y)^2
        for qrPass = 1:2
            gramYB = mygather(full(blockVectorY'*blockVectorBY));
            gramYB = (gramYB'+gramYB)*0.5;
            [cholYB, cholFlagYB] = chol(gramYB);
            if cholFlagYB ~= 0
                error('BLOPEX:lobpcg:ConstraintsNotFullRank',...
                    ['The constraint matrix blockVectorY is not full rank ',...
                    'or/and operatorB is not positive definite.']);
            end
            if issparse(blockVectorY) && isa(cholYB, 'double')
                blockVectorY = blockVectorY / sparse(cholYB);
            else
                blockVectorY = blockVectorY / cholYB;
            end
            if issparse(blockVectorBY) && isa(cholYB, 'double')
                blockVectorBY = blockVectorBY / sparse(cholYB);
            else
                blockVectorBY = blockVectorBY / cholYB;
            end
        end
        clear gramYB cholYB cholFlagYB
    end

    % Build an orthonormal basis Q_C for span(C), C = B*Y (or Y).
    colNormsC = mygather(full(sqrt(sum(conj(blockVectorBY) .* blockVectorBY, 1))));
    if any(colNormsC == 0) || any(~isfinite(colNormsC))
        error('BLOPEX:lobpcg:ConstraintsNotFullRank',...
            'The constraint matrix blockVectorY is not full rank.');
    end
    if issparse(blockVectorBY) && isa(colNormsC, 'double')
        blockVectorQC = blockVectorBY * spdiags(1 ./ colNormsC(:), 0, sizeY, sizeY);
    else
        blockVectorQC = bsxfun(@rdivide, blockVectorBY, colNormsC);
    end
    % Cholesky QR twice (CholeskyQR2): the second pass makes Q_C orthonormal
    % to working precision also if C is ill-conditioned, which the first
    % pass alone does not, so the projections stay accurate; Q_C stays a
    % combination of the columns of C, sparse if C is, unlike with
    % Householder QR, which also follows span(C) less closely
    for qrPass = 1:2
        gramC = mygather(full(blockVectorQC'*blockVectorQC));
        gramC = (gramC'+gramC)*0.5;
        [cholPass, cholFlagC] = chol(gramC);
        if cholFlagC ~= 0
            error('BLOPEX:lobpcg:ConstraintsNotFullRank',...
                'The constraint matrix blockVectorY is not full rank.');
        end
        if issparse(blockVectorQC) && isa(cholPass, 'double')
            blockVectorQC = blockVectorQC / sparse(cholPass);
        else
            blockVectorQC = blockVectorQC / cholPass;
        end
        if qrPass == 1
            cholC = cholPass;
        else
            cholC = cholPass*cholC; %upper triangular, C = Q_C*cholC
        end
    end
    % Keep only Q_C (and Y if operatorB is given): B*Y = Q_C*coordBY with
    % the small upper triangular coordBY, so B*Y itself is not stored
    if isempty(operatorB)
        blockVectorY = [];
    else
        coordBY = cholC*diag(colNormsC);
    end
    clear blockVectorBY colNormsY colNormsC gramC cholC cholPass cholFlagC qrPass gramYB

    if ~isempty(operatorT)
        blockVectorTQC = mygather(feval(operatorT, blockVectorQC));
        check_output_size(blockVectorTQC, size(blockVectorQC), 'operatorT');
        if isa(blockVectorQC, 'double') && isa(blockVectorTQC, 'single')
            blockVectorTQC = double(blockVectorTQC);
        end
        gramYT = mygather(full(blockVectorQC'*blockVectorTQC));
        gramYTNorm = norm(gramYT, 'fro');
        if norm(gramYT - gramYT', 'fro') <= ...
                1e-6 * max(gramYTNorm, eps(class(gramYT)))
            gramYT = (gramYT'+gramYT)*0.5;
        end
        clear gramYTNorm
        % operatorT singular on the constraints, e.g., one that already
        % projects them out, makes gramYT singular: then the preconditioned
        % residuals are projected orthogonally, P_C*T*P_C, instead
        schurPreconditioner = all(isfinite(gramYT(:))) && ...
            rcond(gramYT) > eps(class(gramYT));
        if ~schurPreconditioner
            warning('BLOPEX:lobpcg:PreconditionerSingularOnConstraints',...
                ['operatorT is singular on the constraints, so its output ',...
                'is projected orthogonally onto their complement.']);
            blockVectorTQC = [];
            gramYT = [];
        end
    end

    if ~issparse(blockVectorX) && isa(blockVectorX, 'single')
        if issparse(blockVectorQC)
            blockVectorQC = full(blockVectorQC);
        end
        if issparse(blockVectorY)
            blockVectorY = full(blockVectorY);
        end
        if ~isempty(operatorT) && issparse(blockVectorTQC)
            blockVectorTQC = full(blockVectorTQC);
        end
    end

    colNormsXBefore = mygather(full(sqrt(sum(conj(blockVectorX) .* blockVectorX, 1))));
    for projPass = 1:2
        if isempty(operatorB)
            projCoeffX = mygather(blockVectorQC'*blockVectorX);
            if issparse(blockVectorX) && issparse(blockVectorQC) && isa(projCoeffX, 'double')
                blockVectorX = blockVectorX - blockVectorQC*sparse(projCoeffX);
            else
                blockVectorX = blockVectorX - blockVectorQC*projCoeffX;
            end
        else
            projCoeffX = coordBY'*mygather(full(blockVectorQC'*blockVectorX));
            if issparse(blockVectorX) && issparse(blockVectorY) && isa(projCoeffX, 'double')
                blockVectorX = blockVectorX - blockVectorY*sparse(projCoeffX);
            else
                blockVectorX = blockVectorX - blockVectorY*projCoeffX;
            end
        end
    end
    colNormsXAfter = mygather(full(sqrt(sum(conj(blockVectorX) .* blockVectorX, 1))));
    constraintsCollapsed = any(colNormsXBefore > 0 & ...
        colNormsXAfter <= sqrt(eps(class(colNormsXAfter))) * colNormsXBefore);
    clear projCoeffX projPass colNormsXBefore colNormsXAfter
else
    constraintsCollapsed = false;
end
%Making the initial vectors (operatorB-) orthonormal
if isempty(operatorB)
    %[blockVectorX,gramXBX] = qr(blockVectorX,0);
    if hasConstraints && constraintsCollapsed
        error('BLOPEX:lobpcg:ConstraintsTooTight',...
            'The initial approximation after constraints is not full rank');
    end
    gramXBX=mygather(blockVectorX'*blockVectorX);
    if ~isreal(gramXBX)
        gramXBX=(gramXBX+gramXBX')*0.5;
    end
    [gramXBX,cholFlag]=chol(gramXBX);
    if cholFlag == 0 && hasConstraints && blockSize > 1
        cholColNorms = sqrt(sum(conj(gramXBX) .* gramXBX, 1));
        if any(real(diag(gramXBX))' <= 4 * sqrt(eps(class(gramXBX))) * cholColNorms)
            cholFlag = 1;
        end
        clear cholColNorms
    end
    if  cholFlag ~= 0
        error('BLOPEX:lobpcg:ConstraintsTooTight',...
            'The initial approximation after constraints is not full rank');
    end
    blockVectorX = blockVectorX/gramXBX;
else
    %[blockVectorX,blockVectorBX] = orth(operatorB,blockVectorX);
    if hasConstraints && constraintsCollapsed
        error('BLOPEX:lobpcg:InitialNotFullRank',...
            '%s\n%s', ...
            'The initial approximation after constraints is not ',...
            'full rank or/and operatorB is not positive definite');
    end
    if isnumeric(operatorB)
        blockVectorBX = mygather(operatorB*blockVectorX);
    else
        blockVectorBX = mygather(feval(operatorB,blockVectorX));
    end
    check_output_size(blockVectorBX, size(blockVectorX), 'operatorB');
    gramXBX=mygather(blockVectorX'*blockVectorBX);
    if ~isreal(gramXBX)
        gramXBX=(gramXBX+gramXBX')*0.5;
    end
    [gramXBX,cholFlag]=chol(gramXBX);
    if cholFlag == 0 && hasConstraints && blockSize > 1
        cholColNorms = sqrt(sum(conj(gramXBX) .* gramXBX, 1));
        if any(real(diag(gramXBX))' <= 4 * sqrt(eps(class(gramXBX))) * cholColNorms)
            cholFlag = 1;
        end
        clear cholColNorms
    end
    if  cholFlag ~= 0
        error('BLOPEX:lobpcg:InitialNotFullRank',...
            '%s\n%s', ...
            'The initial approximation after constraints is not ',...
            'full rank or/and operatorB is not positive definite');
    end
    blockVectorX = blockVectorX/gramXBX;
    blockVectorBX = blockVectorBX/gramXBX;
end
% Checking if the problem is big enough for the algorithm,
% i.e. n-sizeY > 5*blockSize
% Theoretically, the algorithm should be able to run if
% n-sizeY > 3*blockSize,
% but the extreme cases might be unstable, so we use 5 instead of 3 here.
if n-sizeY < 5*blockSize
    error('BLOPEX:lobpcg:MatrixTooSmall','%s\n%s', ...
        'The problem size is too small, relative to the block size.',...
        'Try using eig() or eigs() instead.');
end
% Preallocation
residualNormsHistory=zeros(blockSize,maxIterations+2);
lambdaHistory=zeros(blockSize,maxIterations+2);
condestGhistory=zeros(1,maxIterations+1);
blockVectorP=zeros(n,blockSize, 'like', blockVectorX);
if ~isempty(operatorB)
    %like operatorB*X, which may differ from X in class or sparsity
    blockVectorBR=zeros(n,blockSize, 'like', blockVectorBX);
    blockVectorBP=zeros(n,blockSize, 'like', blockVectorBX);
end
%Initial settings for the loop
if isnumeric(operatorA)
    blockVectorAX = mygather(operatorA*blockVectorX);
else
    blockVectorAX = mygather(feval(operatorA,blockVectorX));
end
check_output_size(blockVectorAX, size(blockVectorX), 'operatorA');
%like operatorA*X, which may differ from X in class, e.g., if operatorA
%is single, or sparsity, e.g., if operatorA is full and X sparse; the
%class of A*R sets the switch to explicit Gram matrices, as in SciPy
blockVectorAR=zeros(n,blockSize, 'like', blockVectorAX);
blockVectorAP=zeros(n,blockSize, 'like', blockVectorAX);
if hasConstraints
    if ~issparse(blockVectorAX) && isa(blockVectorAX, 'single')
        if issparse(blockVectorQC)
            blockVectorQC = full(blockVectorQC);
        end
        if issparse(blockVectorY)
            blockVectorY = full(blockVectorY);
        end
        if ~isempty(operatorT) && issparse(blockVectorTQC)
            blockVectorTQC = full(blockVectorTQC);
        end
    end
    if isempty(operatorB)
        if isnumeric(operatorA)
            blockVectorAY = mygather(operatorA*blockVectorQC);
        else
            blockVectorAY = mygather(feval(operatorA,blockVectorQC));
        end
    else
        if isnumeric(operatorA)
            blockVectorAY = mygather(operatorA*blockVectorY);
        else
            blockVectorAY = mygather(feval(operatorA,blockVectorY));
        end
    end
    check_output_size(blockVectorAY, [n, sizeY], 'operatorA');
end
gramXAX = mygather(full(blockVectorX'*blockVectorAX));
gramXAX = (gramXAX + gramXAX')*0.5;
if ~all(isfinite(gramXAX(:)))
    error('BLOPEX:lobpcg:InitialGramNotFinite',...
        'blockVectorX''*operatorA*blockVectorX is not finite.');
end
% X is already (operatorB-)orthonormal, so the initial Rayleigh-Ritz step
% is a standard Hermitian eigenproblem, as in SciPy; the later steps use
% rayleigh_ritz
[coordX,gramXAX]=eig(gramXAX);
[lambda,order]=sort(real(diag(gramXAX))); %eig may not sort the eigenvalues
coordX=coordX(:,order);
if issparse(blockVectorX)
    coordX=sparse(coordX);
end
blockVectorX  =  blockVectorX*coordX;
blockVectorAX = blockVectorAX*coordX;
if ~isempty(operatorB)
    blockVectorBX = blockVectorBX*coordX;
end
clear coordX
condestGhistory(1)=-log10(eps(class(lambda)))/2; %if too small cause unnecessary restarts
lambdaHistory(1:blockSize,1) = mygather(lambda);
activeMask = true(blockSize,1);
% currentBlockSize = blockSize; %iterate all
%
% restart=1;%steepest descent
%The main part of the method is the loop of the CG method: begin
%The extra pass maxIterations+1 only computes the residuals of the last
%iterate, for the convergence check and the histories, and then stops.
explicitGramFlag = false; %implicit Gram matrices until the residuals are small
%Whether A*X and B*X were just computed, not updated by the recurrence, and
%whether their last recomputation for dependent residuals did not help,
%gh-27325 (as in SciPy)
axFresh = true;
retryUseless = false;
%The constraints for b_orthonormalize_reduce, empty if there are none: Q_C,
%A*Q_C or A*Y, and with operatorB also Y and coordBY
if ~hasConstraints
    blockVectorQC = [];
    blockVectorAY = [];
end
if ~hasConstraints || isempty(operatorB)
    coordBY = [];
end
for iterationNumber=1:maxIterations+1
    
    %     %Computing the active residuals
    %     if isempty(operatorB)
    %%         if currentBlockSize > 1
    %%             blockVectorR(:,activeMask)=blockVectorAX(:,activeMask) - ...
    %%                 blockVectorX(:,activeMask)*spdiags(lambda(activeMask),0,currentBlockSize,currentBlockSize);
    %%         else
    %%             blockVectorR(:,activeMask)=blockVectorAX(:,activeMask) - ...
    %%                 blockVectorX(:,activeMask)*lambda(activeMask);
    %%         end
    %         blockVectorR(:,activeMask)=blockVectorAX(:,activeMask) - ...
    %         bsxfun(@times,blockVectorX(:,activeMask),lambda(activeMask)');
    %     else
    %%         if currentBlockSize > 1
    %%             blockVectorR(:,activeMask)=blockVectorAX(:,activeMask) - ...
    %%                 blockVectorBX(:,activeMask)*spdiags(lambda(activeMask),0,currentBlockSize,currentBlockSize);
    %%         else
    %%             blockVectorR(:,activeMask)=blockVectorAX(:,activeMask) - ...
    %%                 blockVectorBX(:,activeMask)*lambda(activeMask);
    %%         end
    %         blockVectorR(:,activeMask)=blockVectorAX(:,activeMask) - ...
    %         bsxfun(@times,blockVectorBX(:,activeMask),lambda(activeMask)');
    %     end
    
    %The residuals are computed from A*X and B*X updated by the recurrence.
    %Near attainable accuracy, more so in single, its errors can make the
    %residuals nearly dependent, while those of operatorA times X are not:
    %on a Sakurai matrix in single, 10 of 20 runs stopped early without
    %the retry below. If the Cholesky factorization of the residuals' Gram
    %matrix fails, or its factor is too ill-conditioned (Cholesky can pass
    %on a numerically singular Gram matrix), A*X and B*X are recomputed, and
    %the residuals from them, and P is dropped in this step. If the
    %residuals are still dependent, the iterations have run out of space,
    %e.g., in an invariant subspace of dimension less than twice the block
    %size: they go on in the space that is left, with the independent
    %directions of the residuals, gh-27325 (as in SciPy). A*X and B*X are
    %not recomputed if they are fresh, nor after a recomputation that did
    %not help, until the residuals are independent again; but they are
    %recomputed before the iterations stop, if no direction is left
    residualRefreshed = 0;
    stopIterations = false;
    for residualPass = 1:2
        if residualPass == 2
            if verbosityLevel
                fprintf(['Restart on step %i with A*X and B*X recomputed, ',...
                    'as the residuals were not full rank \n'],iterationNumber);
            end
            if isnumeric(operatorA)
                blockVectorAX = mygather(operatorA*blockVectorX);
            else
                blockVectorAX = mygather(feval(operatorA,blockVectorX));
            end
            if ~isempty(operatorB)
                if isnumeric(operatorB)
                    blockVectorBX = mygather(operatorB*blockVectorX);
                else
                    blockVectorBX = mygather(feval(operatorB,blockVectorX));
                end
            end
            residualRefreshed = 1;
            axFresh = true;
        end
        %Computing all residuals
        if isempty(operatorB)
            %         if blockSize > 1
            %     
            %                 blockVectorX*spdiags(lambda,0,blockSize,blockSize);
            %         else
            %             blockVectorR = blockVectorAX - blockVectorX*lambda;
            %             %to make blockVectorR full when lambda is just a scalar
            %         end

            if issparse(blockVectorX) && isa(lambda,'double')
                blockVectorR = blockVectorAX - ...
                    blockVectorX*spdiags(lambda,0,blockSize,blockSize);
            else
                blockVectorR = blockVectorAX - ...
                    bsxfun(@times,blockVectorX,lambda');
            end
        else
            %        if blockSize > 1
            %     
            %                 blockVectorBX*spdiags(lambda,0,blockSize,blockSize);
            %        else
            %             blockVectorR = blockVectorAX - blockVectorBX*lambda;
            %        end

            if issparse(blockVectorX) && isa(lambda,'double')
                blockVectorR = blockVectorAX - ...
                    blockVectorBX*spdiags(lambda,0,blockSize,blockSize);
            else
                blockVectorR = blockVectorAX - ...
                    bsxfun(@times,blockVectorBX,lambda');
            end
        end
    
        %Projecting all residuals onto C^\perp = (B*Y)^\perp before measuring norms
        if hasConstraints
            if ~issparse(blockVectorR) && isa(blockVectorR, 'single')
                if issparse(blockVectorQC)
                    blockVectorQC = full(blockVectorQC);
                end
                if issparse(blockVectorY)
                    blockVectorY = full(blockVectorY);
                end
                if ~isempty(operatorT) && issparse(blockVectorTQC)
                    blockVectorTQC = full(blockVectorTQC);
                end
                if issparse(blockVectorAY)
                    blockVectorAY = full(blockVectorAY);
                end
            end
            for projPass = 1:2
                projCoeffR = mygather(blockVectorQC'*blockVectorR);
                if issparse(blockVectorR) && issparse(blockVectorQC) && isa(projCoeffR, 'double')
                    blockVectorR = blockVectorR - blockVectorQC*sparse(projCoeffR);
                else
                    blockVectorR = blockVectorR - blockVectorQC*projCoeffR;
                end
            end
            clear projCoeffR projPass
        end
    
        residualNorms = mygather(full(sqrt(sum(conj(blockVectorR).*blockVectorR)')));
        residualNormsHistory(1:blockSize,iterationNumber) = ...
            mygather(residualNorms);
    
        %index antifreeze, also with the residual norms recomputed in pass 2
        activeMask = full(residualNorms > residualTolerance) & activeMask;
        %activeMask = full(residualNorms > residualTolerance);
        %above allows vectors back into active, which causes problems with frosen Ps
        %activeMask = full(residualNorms > 0);      %iterate all, ignore freeze
        
        currentBlockSize = mygather(sum(activeMask));
        if  currentBlockSize == 0
            stopIterations = true;
            break %all eigenpairs converged
        end
        if residualPass == 1 && iterationNumber > maxIterations
            stopIterations = true;
            break %maxIterations steps are done; the last iterate is checked
        end
    
        %Applying the (constraint-projected) preconditioner operatorT to active residuals
        if ~isempty(operatorT)
            if hasConstraints && schurPreconditioner
                blockVectorR(:,activeMask) = blockVectorR(:,activeMask) - ...
                    blockVectorQC*(gramYT\mygather(full(blockVectorTQC'*...
                    blockVectorR(:,activeMask))));
            end
            blockVectorR(:,activeMask) = ...
                mygather(feval(operatorT,blockVectorR(:,activeMask)));
            if hasConstraints
                for projPass = 1:2
                    if schurPreconditioner
                        blockVectorR(:,activeMask) = blockVectorR(:,activeMask) - ...
                            blockVectorTQC*(gramYT\mygather(full(blockVectorQC'*...
                            blockVectorR(:,activeMask))));
                    else
                        blockVectorR(:,activeMask) = blockVectorR(:,activeMask) - ...
                            blockVectorQC*mygather(full(blockVectorQC'*...
                            blockVectorR(:,activeMask)));
                    end
                end
                clear projPass
            end
        end
    
        %Making active (preconditioned) residuals orthogonal to blockVectorX
        if isempty(operatorB)
            blockVectorR(:,activeMask) = blockVectorR(:,activeMask) - ...
                blockVectorX*mygather(blockVectorX'*blockVectorR(:,activeMask));
        else
            blockVectorR(:,activeMask) = blockVectorR(:,activeMask) - ...
                blockVectorX*mygather(blockVectorBX'*blockVectorR(:,activeMask));
        end
    
        %Making active residuals orthonormal; gramRBR is kept for
        %b_orthonormalize_reduce
        if isempty(operatorB)
            %[blockVectorR(:,activeMask),gramRBR]=...
            %qr(blockVectorR(:,activeMask),0); %to increase stability
            gramRBR=mygather(blockVectorR(:,activeMask)'*blockVectorR(:,activeMask));
        else
            if isnumeric(operatorB)
                blockVectorBR(:,activeMask) = ...
                    mygather(operatorB*blockVectorR(:,activeMask));
            else
                blockVectorBR(:,activeMask) = ...
                    mygather(feval(operatorB,blockVectorR(:,activeMask)));
            end
            gramRBR=mygather(blockVectorR(:,activeMask)'*blockVectorBR(:,activeMask));
        end
        if ~isreal(gramRBR)
            gramRBR=(gramRBR+gramRBR')*0.5;
        end
        [cholRBR,cholFlag]=chol(gramRBR);
        if cholFlag == 0 && ill_conditioned_factor(cholRBR)
            cholFlag = -1; %numerically dependent, gh-27325
        end
        if  cholFlag == 0
            blockVectorR(:,activeMask) = blockVectorR(:,activeMask)/cholRBR;
            if ~isempty(operatorB)
                blockVectorBR(:,activeMask) = ...
                    blockVectorBR(:,activeMask)/cholRBR;
            end
            activeRMask = activeMask;
            retryUseless = false;
            break
        end
        if residualPass == 1 && ~axFresh && ~retryUseless
            continue %retry with A*X and B*X recomputed
        end
        %Keep the independent directions of the residuals, in the first of
        %the active columns, marked by activeRMask, gh-27325
        if isempty(operatorB)
            reducedR = b_orthonormalize_reduce(gramRBR, ...
                blockVectorR(:,activeMask), [], [], blockVectorX, [], ...
                blockVectorQC, blockVectorY, coordBY, [], false, mygather);
        else
            [reducedR, reducedBR] = b_orthonormalize_reduce(gramRBR, ...
                blockVectorR(:,activeMask), blockVectorBR(:,activeMask), ...
                [], blockVectorX, blockVectorBX, blockVectorQC, ...
                blockVectorY, coordBY, [], false, mygather);
        end
        if ~isempty(reducedR)
            activeIdx = find(activeMask);
            activeRMask = false(blockSize, 1);
            activeRMask(activeIdx(1:size(reducedR, 2))) = true;
            blockVectorR(:,activeRMask) = reducedR;
            if ~isempty(operatorB)
                blockVectorBR(:,activeRMask) = reducedBR;
            end
            if residualPass == 2
                retryUseless = true; %the recomputation did not help
            end
            break
        end
        if axFresh
            if isempty(operatorB)
                warning('BLOPEX:lobpcg:ResidualNotFullRank',...
                    'The residual is not full rank.');
            else
                warning('BLOPEX:lobpcg:ResidualNotFullRankOrElse',...
                    ['The residual is not full rank or/and operatorB ',...
                    'is not positive definite.']);
            end
            stopIterations = true;
            break
        end
        %no direction is left, but A*X is not fresh: A*X and B*X are
        %recomputed before the iterations stop
    end
    if stopIterations
        break
    end
    clear gramRBR cholRBR reducedR reducedBR activeIdx;
    if hasConstraints
        for projPass = 1:2
            if isempty(operatorB)
                alphaR = mygather(blockVectorQC'*blockVectorR(:,activeRMask));
                if issparse(blockVectorR) && issparse(blockVectorQC) && isa(alphaR, 'double')
                    blockVectorR(:,activeRMask) = blockVectorR(:,activeRMask) - ...
                        blockVectorQC*sparse(alphaR);
                else
                    blockVectorR(:,activeRMask) = blockVectorR(:,activeRMask) - ...
                        blockVectorQC*alphaR;
                end
            else
                alphaR = coordBY'*mygather(full(blockVectorQC'*...
                    blockVectorR(:,activeRMask)));
                if issparse(blockVectorR) && issparse(blockVectorY) && isa(alphaR, 'double')
                    blockVectorR(:,activeRMask) = blockVectorR(:,activeRMask) - ...
                        blockVectorY*sparse(alphaR);
                else
                    blockVectorR(:,activeRMask) = blockVectorR(:,activeRMask) - ...
                        blockVectorY*alphaR;
                end
                if issparse(blockVectorBR) && issparse(blockVectorQC) && isa(alphaR, 'double')
                    blockVectorBR(:,activeRMask) = blockVectorBR(:,activeRMask) - ...
                        blockVectorQC*sparse(coordBY*alphaR);
                else
                    blockVectorBR(:,activeRMask) = blockVectorBR(:,activeRMask) - ...
                        blockVectorQC*(coordBY*alphaR);
                end
            end
        end
        clear alphaR projPass
    end
    
    if isnumeric(operatorA)
        blockVectorAR(:,activeRMask) = ...
            mygather(operatorA*blockVectorR(:,activeRMask));
    else
        blockVectorAR(:,activeRMask) = ...
            mygather(feval(operatorA,blockVectorR(:,activeRMask)));
    end
    
    condestGmean = mean(condestGhistory(max(1,iterationNumber-10-...
        round(log(currentBlockSize))):iterationNumber));
    
    %  restart=1;
    
    % The Raileight-Ritz method for [blockVectorX blockVectorR blockVectorP]
    if isa(blockVectorAR, 'single')    % single initial
        myeps = 1; % play safe
    elseif isa(blockVectorR, 'single') %single somethings else
        myeps = eps(single(1));
    else                               % double everything
        myeps = eps;
    end
    % explicit Gram matrices near convergence, suggested by Garrett Moran,
    % private; once explicit, always explicit, as in SciPy, since switching
    % back would reintroduce the assumptions of the implicit Gram matrices.
    % The residual norms are relative to the largest Ritz value in modulus
    % if it exceeds 1, so that scaling operatorA up does not delay the switch
    explicitGramFlag = explicitGramFlag || ~any(mygather(residualNorms) > ...
        myeps^0.6*max(1, mygather(max(abs(lambda)))));
    
    activeRSize=nnz(activeRMask); %fewer than active if R was reduced
    if iterationNumber == 1
        restart=1;
    else
        restart=0;
    end
    if residualRefreshed
        %P is dropped after A*X and B*X are recomputed, also if that did
        %not help: P comes from the residuals of the updated A*X
        restart=1;
    end
    
    % (A*X)'*R and below (B*X)'*R, not X'*(A*R) and X'*(B*R) as in SciPy:
    % the rows of X in the Gram matrices then use only the A*X and B*X
    % updated in the loop, as in gramXAX and gramXAP. With the fresh A*R
    % instead, iterations continued past convergence, where [X R P] is
    % nearly dependent, gave spurious Ritz values (in the test
    % test_non_invariant_forced_iteration_stability)
    gramXAR=mygather(full(blockVectorAX'*blockVectorR(:,activeRMask)));
    gramRAR=mygather(full(blockVectorAR(:,activeRMask)'*blockVectorR(:,activeRMask)));
    gramRAR=(gramRAR'+gramRAR)*0.5;
    
    if explicitGramFlag
        gramXAX=mygather(full(blockVectorAX'*blockVectorX));
        gramXAX=(gramXAX'+gramXAX)*0.5;
        if isempty(operatorB)
            gramXBX=mygather(full(blockVectorX'*blockVectorX));
            gramRBR=mygather(full(blockVectorR(:,activeRMask)'*...
                blockVectorR(:,activeRMask)));
            gramXBR=mygather(full(blockVectorX'*blockVectorR(:,activeRMask)));
        else
            gramXBX=mygather(full(blockVectorBX'*blockVectorX));
            gramRBR=mygather(full(blockVectorBR(:,activeRMask)'*...
                blockVectorR(:,activeRMask)));
            gramXBR=mygather(full(blockVectorBX'*blockVectorR(:,activeRMask)));
        end
        gramXBX=(gramXBX'+gramXBX)*0.5;
        gramRBR=(gramRBR'+gramRBR)*0.5;
        
    end
    
    %Making active conjugate directions orthonormal, only if P is kept:
    %restart is already 1 on the first step and after A*X and B*X were
    %recomputed above, and P is then dropped, as in SciPy, with no work on
    %it. The Cholesky factorization of P'*B*P below only sets restart to 1,
    %when it fails: resetting it to 0 on success kept P after the
    %recomputation. If P is numerically dependent, but has not drifted, its
    %independent directions are kept, in the first of the active columns,
    %marked by activePMask, gh-27325 (as in SciPy)
    activePMask = activeMask;
    if iterationNumber > 1 && ~restart
        skewedPBP = false;
        if isempty(operatorB)
            %[blockVectorP(:,activeMask),gramPBP] = qr(blockVectorP(:,activeMask),0);
            gramPBP=mygather(blockVectorP(:,activeMask)'*blockVectorP(:,activeMask));
        else
            gramPBP=mygather(blockVectorP(:,activeMask)'*blockVectorBP(:,activeMask));
            %B*P is updated by the recurrence, as A*P is; see the test of
            %P'*(A*P) in the Rayleigh-Ritz step below
            skewedPBP = is_skewed(gramPBP);
        end
        if ~skewedPBP
            if ~isreal(gramPBP)
                gramPBP=(gramPBP+gramPBP')*0.5;
            end
            %gramPBP is kept for b_orthonormalize_reduce
            [cholPBP,cholFlag]=chol(gramPBP);
            if cholFlag == 0 && ill_conditioned_factor(cholPBP)
                cholFlag = -1; %numerically dependent, gh-27325
            end
        end
        if skewedPBP
            if verbosityLevel
                fprintf(['Restart on step %i as B*P drifted from ',...
                    'operatorB times P \n'],iterationNumber);
            end
            restart = 1;
        elseif  cholFlag == 0
            blockVectorP(:,activeMask) = ...
                blockVectorP(:,activeMask)/cholPBP;
            blockVectorAP(:,activeMask) = ...
                blockVectorAP(:,activeMask)/cholPBP;
            if ~isempty(operatorB)
                blockVectorBP(:,activeMask) = ...
                    blockVectorBP(:,activeMask)/cholPBP;
            end
        else
            if isempty(operatorB)
                [reducedP, ~, reducedAP] = b_orthonormalize_reduce( ...
                    gramPBP, blockVectorP(:,activeMask), [], ...
                    blockVectorAP(:,activeMask), [], [], blockVectorQC, ...
                    blockVectorY, coordBY, blockVectorAY, false, mygather);
            else
                [reducedP, reducedBP, reducedAP] = b_orthonormalize_reduce( ...
                    gramPBP, blockVectorP(:,activeMask), ...
                    blockVectorBP(:,activeMask), blockVectorAP(:,activeMask), ...
                    [], [], blockVectorQC, blockVectorY, coordBY, ...
                    blockVectorAY, true, mygather);
            end
            if isempty(reducedP)
                %no warning by default, as for the other restarts and in
                %SciPy, since lobpcg goes on without P in this step
                if verbosityLevel
                    if isempty(operatorB)
                        warning('BLOPEX:lobpcg:DirectionNotFullRank',...
                            'The direction matrix is not full rank.');
                    else
                        warning('BLOPEX:lobpcg:DirectionNotFullRank',...
                            ['The direction matrix is not full rank ',...
                            'or/and operatorB is not positive definite.']);
                    end
                end
                restart = 1;
            else
                activeIdx = find(activeMask);
                activePMask = false(blockSize, 1);
                activePMask(activeIdx(1:size(reducedP, 2))) = true;
                blockVectorP(:,activePMask) = reducedP;
                blockVectorAP(:,activePMask) = reducedAP;
                if ~isempty(operatorB)
                    blockVectorBP(:,activePMask) = reducedBP;
                end
            end
        end
        clear gramPBP cholPBP reducedP reducedBP reducedAP activeIdx
        if hasConstraints && ~restart
            for projPass = 1:2
                if isempty(operatorB)
                    alphaP = mygather(blockVectorQC'*blockVectorP(:,activePMask));
                    if issparse(blockVectorP) && issparse(blockVectorQC) && isa(alphaP, 'double')
                        blockVectorP(:,activePMask) = blockVectorP(:,activePMask) - ...
                            blockVectorQC*sparse(alphaP);
                    else
                        blockVectorP(:,activePMask) = blockVectorP(:,activePMask) - ...
                            blockVectorQC*alphaP;
                    end
                    if issparse(blockVectorAP) && issparse(blockVectorAY) && isa(alphaP, 'double')
                        blockVectorAP(:,activePMask) = blockVectorAP(:,activePMask) - ...
                            blockVectorAY*sparse(alphaP);
                    else
                        blockVectorAP(:,activePMask) = blockVectorAP(:,activePMask) - ...
                            blockVectorAY*alphaP;
                    end
                else
                    alphaP = coordBY'*mygather(full(blockVectorQC'*...
                        blockVectorP(:,activePMask)));
                    if issparse(blockVectorP) && issparse(blockVectorY) && isa(alphaP, 'double')
                        blockVectorP(:,activePMask) = blockVectorP(:,activePMask) - ...
                            blockVectorY*sparse(alphaP);
                    else
                        blockVectorP(:,activePMask) = blockVectorP(:,activePMask) - ...
                            blockVectorY*alphaP;
                    end
                    if issparse(blockVectorBP) && issparse(blockVectorQC) && isa(alphaP, 'double')
                        blockVectorBP(:,activePMask) = blockVectorBP(:,activePMask) - ...
                            blockVectorQC*sparse(coordBY*alphaP);
                    else
                        blockVectorBP(:,activePMask) = blockVectorBP(:,activePMask) - ...
                            blockVectorQC*(coordBY*alphaP);
                    end
                    if issparse(blockVectorAP) && issparse(blockVectorAY) && isa(alphaP, 'double')
                        blockVectorAP(:,activePMask) = blockVectorAP(:,activePMask) - ...
                            blockVectorAY*sparse(alphaP);
                    else
                        blockVectorAP(:,activePMask) = blockVectorAP(:,activePMask) - ...
                            blockVectorAY*alphaP;
                    end
                end
            end
            clear alphaP projPass
        end
    end
    if restart
        activePSize = 0;
    else
        activePSize = nnz(activePMask); %fewer than active if P was reduced
    end
    
    for cond_try=1:2           %cond_try == 2 when restart
        
        if ~restart
            gramXAP=mygather(full(blockVectorAX'*blockVectorP(:,activePMask)));
            gramRAP=mygather(full(blockVectorAR(:,activeRMask)'*...
                blockVectorP(:,activePMask)));
            gramPAP=mygather(full(blockVectorAP(:,activePMask)'*...
                blockVectorP(:,activePMask)));
            %A*P is updated by the recurrence, never recomputed, so P'*(A*P)
            %is Hermitian only while A*P stays consistent with operatorA
            %times P. Past stagnation, P is rounding noise, the two terms of
            %its update nearly cancel, and the error of A*P can grow in every
            %step until the Rayleigh-Ritz step gives Ritz values below the
            %exact ones: in forced iterations past convergence, 0 to 3 of
            %100 runs returned a wrong eigenvalue, in MATLAB and Octave, in
            %double and single, with and without operatorB. P is dropped, as
            %for an ill-conditioned gramB, once P'*(A*P) is not Hermitian
            %beyond sqrt(eps)
            if is_skewed(gramPAP)
                if verbosityLevel
                    fprintf(['Restart on step %i as A*P drifted from ',...
                        'operatorA times P \n'],iterationNumber);
                end
                restart=1;
                continue
            end
            gramPAP=(gramPAP'+gramPAP)*0.5;
            
            if explicitGramFlag
                gramA = [ gramXAX     gramXAR     gramXAP
                    gramXAR'    gramRAR     gramRAP
                    gramXAP'     gramRAP'    gramPAP ];
            else
                gramA = [ diag(lambda)  gramXAR  gramXAP
                    gramXAR'      gramRAR  gramRAP
                    gramXAP'      gramRAP'  gramPAP ];
            end
            
            clear gramXAP  gramRAP gramPAP
            
            if isempty(operatorB)
                gramXBP=mygather(full(blockVectorX'*blockVectorP(:,activePMask)));
                gramRBP=mygather(full(blockVectorR(:,activeRMask)'*...
                    blockVectorP(:,activePMask)));
            else
                gramXBP=mygather(full(blockVectorBX'*blockVectorP(:,activePMask)));
                gramRBP=mygather(full(blockVectorBR(:,activeRMask)'*...
                    blockVectorP(:,activePMask)));
                %or blockVectorR(:,activeRMask)'*blockVectorBP(:,activePMask);
            end
            
            if explicitGramFlag
                if isempty(operatorB)
                    gramPBP=mygather(full(blockVectorP(:,activePMask)'*...
                        blockVectorP(:,activePMask)));
                else
                    gramPBP=mygather(full(blockVectorBP(:,activePMask)'*...
                        blockVectorP(:,activePMask)));
                end
                gramPBP=(gramPBP'+gramPBP)*0.5;
                gramB = [ gramXBX  gramXBR  gramXBP
                    gramXBR' gramRBR  gramRBP
                    gramXBP' gramRBP' gramPBP ];
                clear   gramPBP
            else
                gramClass = class(gramA); %as for the [X R] Gram matrix below
                gramB=[eye(blockSize,gramClass) ...
                    zeros(blockSize,activeRSize,gramClass) gramXBP
                    zeros(activeRSize,blockSize,gramClass) ...
                    eye(activeRSize,gramClass) gramRBP
                    gramXBP' gramRBP' eye(activePSize,gramClass) ];
            end
            
            clear gramXBP  gramRBP;
            
        else
            
            if explicitGramFlag
                gramA = [ gramXAX   gramXAR
                    gramXAR'    gramRAR  ];
                gramB = [ gramXBX  gramXBR
                    gramXBR' gramRBR  ];  %computed R'*B*R, as in SciPy
                clear gramXAX gramXBX gramXBR gramRBR
            else
                gramA = [ diag(lambda)  gramXAR
                    gramXAR'        gramRAR  ];
                gramB = eye(blockSize+activeRSize, class(gramA));
            end
            
            clear gramXAR gramRAR;
            
        end
        
        % Why not eig(gramA,gramB) for the Rayleigh-Ritz step below: if gramB
        % is not numerically positive definite, eig in MATLAB and Octave
        % silently switches from Cholesky to QZ, even with the 'chol' flag,
        % and returns unsorted, possibly spurious eigenvalues (e.g., 1e12)
        % and eigenvectors that are not gramB-orthonormal, so X loses its
        % B-orthonormality. chol gives the failure signal that SciPy gets
        % from LAPACK sygv in eigh, and its factor is reused below, so gramB
        % is factored once. As in SciPy, a failed step is redone without P;
        % if even [X R] fails, the iterations stop below.
        % Non-finite Gram matrices, e.g., from operators returning NaN or
        % Inf, fail in the same way, since chol may not detect them
        if all(isfinite(gramA(:))) && all(isfinite(gramB(:)))
            [cholGramB, cholFlagGramB] = chol(gramB);
        else
            cholFlagGramB = 1;
        end
        if cholFlagGramB ~= 0
            if restart
                break
            end
            if verbosityLevel
                fprintf(['Restart on step %i as the Gram matrix is not ',...
                    'finite or not positive definite \n'],iterationNumber);
            end
            restart=1;
            continue
        end

        %cond(gramB) is capped at 1/eps, so that a singular gramB, with
        %cond(gramB) = Inf, cannot make condestGmean infinite afterwards
        condestG = min(log10(cond(gramB)), -log10(eps(class(gramB))))+1;
        %the thresholds 2 = 1+1 and 8 = 1+7 for double are scaled to the
        %precision of gramB, e.g., to 1+0.44 and 1+7*0.44 for single
        condScale = log10(eps(class(gramB)))/log10(eps);
        if (condestG/condestGmean > 2 && condestG > 1+condScale) || ...
                condestG > 1+7*condScale
            %black magic - need to guess the restart
            if verbosityLevel
                fprintf('Restart on step %i as condestG %5.4e \n',...
                    iterationNumber,condestG);
            end
            if cond_try == 1 && ~restart
                restart=1; %steepest descent restart for stability
            else
                warning('BLOPEX:lobpcg:IllConditioning',...
                    'Gramm matrix ill-conditioned: results unpredictable');
                break %[X R] Gram matrices already built; inputs cleared
            end
        else
            break
        end
        
    end
    
    if cholFlagGramB ~= 0
        warning('BLOPEX:lobpcg:GramNotPositiveDefinite',...
            ['The Gram matrices of [X R] are not finite or not positive ',...
            'definite, or/and operatorB is not positive definite; ',...
            'iterations stop.']);
        break
    end
    
    % Not eig(gramA,gramB), which would factor gramB again and could switch
    % to QZ (see the chol call above): the Ritz pairs come from the factor,
    % as in eigh in SciPy (scipy/sparse/linalg/_eigen/lobpcg/lobpcg.py on
    % main, lines 881-913), with ascending lambda and gramB-orthonormal coordX
    [coordX,lambda]=rayleigh_ritz(gramA,cholGramB,blockSize);
    
    clear gramA gramB cholGramB
    
    if issparse(blockVectorX)
        coordX=sparse(coordX);
    end
    
    if ~restart
        blockVectorP =  blockVectorR(:,activeRMask)*...
            coordX(blockSize+1:blockSize+activeRSize,:) + ...
            blockVectorP(:,activePMask)*...
            coordX(blockSize+activeRSize+1:blockSize + ...
            activeRSize+activePSize,:);
        blockVectorAP = blockVectorAR(:,activeRMask)*...
            coordX(blockSize+1:blockSize+activeRSize,:) + ...
            blockVectorAP(:,activePMask)*...
            coordX(blockSize+activeRSize+1:blockSize + ...
            activeRSize+activePSize,:);
        if ~isempty(operatorB)
            blockVectorBP = blockVectorBR(:,activeRMask)*...
                coordX(blockSize+1:blockSize+activeRSize,:) + ...
                blockVectorBP(:,activePMask)*...
                coordX(blockSize+activeRSize+1:blockSize+activeRSize+activePSize,:);
        end
    else %use block steepest descent
        blockVectorP =   blockVectorR(:,activeRMask)*...
            coordX(blockSize+1:blockSize+activeRSize,:);
        blockVectorAP = blockVectorAR(:,activeRMask)*...
            coordX(blockSize+1:blockSize+activeRSize,:);
        if ~isempty(operatorB)
            blockVectorBP = blockVectorBR(:,activeRMask)*...
                coordX(blockSize+1:blockSize+activeRSize,:);
        end
    end
    
    blockVectorX = blockVectorX*coordX(1:blockSize,:) + blockVectorP;
    blockVectorAX = blockVectorAX*coordX(1:blockSize,:) + blockVectorAP;
    if ~isempty(operatorB)
        blockVectorBX = blockVectorBX*coordX(1:blockSize,:) + blockVectorBP;
    end
    clear coordX
    axFresh = false; %A*X and B*X are now updated by the recurrence
    if hasConstraints
        for projPass = 1:2
            if isempty(operatorB)
                alphaX = mygather(blockVectorQC'*blockVectorX);
                if issparse(blockVectorX) && issparse(blockVectorQC) && isa(alphaX, 'double')
                    blockVectorX = blockVectorX - blockVectorQC*sparse(alphaX);
                else
                    blockVectorX = blockVectorX - blockVectorQC*alphaX;
                end
                if issparse(blockVectorAX) && issparse(blockVectorAY) && isa(alphaX, 'double')
                    blockVectorAX = blockVectorAX - blockVectorAY*sparse(alphaX);
                else
                    blockVectorAX = blockVectorAX - blockVectorAY*alphaX;
                end
            else
                alphaX = coordBY'*mygather(full(blockVectorQC'*blockVectorX));
                if issparse(blockVectorX) && issparse(blockVectorY) && isa(alphaX, 'double')
                    blockVectorX = blockVectorX - blockVectorY*sparse(alphaX);
                else
                    blockVectorX = blockVectorX - blockVectorY*alphaX;
                end
                if issparse(blockVectorBX) && issparse(blockVectorQC) && isa(alphaX, 'double')
                    blockVectorBX = blockVectorBX - blockVectorQC*sparse(coordBY*alphaX);
                else
                    blockVectorBX = blockVectorBX - blockVectorQC*(coordBY*alphaX);
                end
                if issparse(blockVectorAX) && issparse(blockVectorAY) && isa(alphaX, 'double')
                    blockVectorAX = blockVectorAX - blockVectorAY*sparse(alphaX);
                else
                    blockVectorAX = blockVectorAX - blockVectorAY*alphaX;
                end
            end
        end
        clear alphaX projPass
    end
    %%end RR
    
    lambdaHistory(1:blockSize,iterationNumber+1) = mygather(lambda);
    condestGhistory(iterationNumber+1) = mygather(condestG);
    
    if verbosityLevel
        fprintf('Iteration %i current block size %i \n',...
            iterationNumber,currentBlockSize);
        fprintf('Eigenvalues lambda %17.16e \n',mygather(lambda));
        fprintf('Residual Norms %e \n',mygather(residualNorms'));
    end
end
%The main step of the method was the CG cycle: end
%Postprocessing
%The last iterate is postprocessed, not the one with the smallest mean
%residual norm, as SciPy does (lobpcg.py on main, lines 702-707, 989-993
%and 1009, ending its histories there too). The residual norms in the
%loop use A*X updated by the recurrence, so near convergence they fall far
%below the attainable eps*norm(A), e.g., to 1e-17 for the 3-D Laplacian,
%and do not tell which iterate is the most accurate: with tol = 0 (grid
%20x21x22, blockSize 4, double and single, with and without
%preconditioning), the true residual norms of the best iterate were at
%most 2.3 times smaller than those of the last one, and those of SciPy's
%choice at most 1.7 times; not worth one more n-by-blockSize array and
%returning an earlier iterate.
%Making sure blockVectorX satisfies the blockVectorY constraints before final RR
if hasConstraints
    for projPass = 1:2
        if isempty(operatorB)
            projCoeffX = mygather(blockVectorQC'*blockVectorX);
            if issparse(blockVectorX) && issparse(blockVectorQC) && isa(projCoeffX, 'double')
                blockVectorX = blockVectorX - blockVectorQC*sparse(projCoeffX);
            else
                blockVectorX = blockVectorX - blockVectorQC*projCoeffX;
            end
        else
            projCoeffX = coordBY'*mygather(full(blockVectorQC'*blockVectorX));
            if issparse(blockVectorX) && issparse(blockVectorY) && isa(projCoeffX, 'double')
                blockVectorX = blockVectorX - blockVectorY*sparse(projCoeffX);
            else
                blockVectorX = blockVectorX - blockVectorY*projCoeffX;
            end
        end
    end
    clear projCoeffX projPass
end
%Making sure blockVectorX's are "exactly" othonormalized by final "exact" RR
if isempty(operatorB)
    gramXBX=mygather(full(blockVectorX'*blockVectorX));
else
    if isnumeric(operatorB)
        blockVectorBX = mygather(operatorB*blockVectorX);
    else
        blockVectorBX = mygather(feval(operatorB,blockVectorX));
    end
    gramXBX = mygather(full(blockVectorX'*blockVectorBX));
end
gramXBX=(gramXBX'+gramXBX)*0.5;
if isnumeric(operatorA)
    blockVectorAX = mygather(operatorA*blockVectorX);
else
    blockVectorAX = mygather(feval(operatorA,blockVectorX));
end
gramXAX = mygather(full(blockVectorX'*blockVectorAX));
gramXAX = (gramXAX + gramXAX')*0.5;
%Raileigh-Ritz for blockVectorX, which is already operatorB-orthonormal.
%Not eig(gramXAX,gramXBX): it would silently switch to QZ if X'*B*X were
%not positive definite (see the chol call in the loop); the step is then
%skipped with a warning instead, as for non-finite Gram matrices, and
%otherwise uses the Cholesky factor
finalRayleighRitz = all(isfinite(gramXAX(:))) && all(isfinite(gramXBX(:)));
if finalRayleighRitz
    [cholGramB, cholFlagGramB] = chol(gramXBX);
    finalRayleighRitz = cholFlagGramB == 0;
end
if finalRayleighRitz
    [coordX,lambda]=rayleigh_ritz(gramXAX,cholGramB,blockSize);
else
    warning('BLOPEX:lobpcg:GramNotPositiveDefinite',...
        ['The final Gram matrices are not finite or ',...
        'blockVectorX''*operatorB*blockVectorX is not positive definite; ',...
        'the final Rayleigh-Ritz step is skipped.']);
    coordX=eye(blockSize);
end
clear cholGramB cholFlagGramB
if issparse(blockVectorX)
    coordX=sparse(coordX);
end
blockVectorX  =   blockVectorX*coordX;
blockVectorAX  =  blockVectorAX*coordX;
if ~isempty(operatorB)
    blockVectorBX  =  blockVectorBX*coordX;
end
%Computing all residuals
if isempty(operatorB)
    %     if blockSize > 1
    % 
    %             blockVectorX*spdiags(lambda,0,blockSize,blockSize);
    %     else
    %         blockVectorR = blockVectorAX - blockVectorX*lambda;
    %     end
    blockVectorR = blockVectorAX - ...
        bsxfun(@times,blockVectorX,lambda');
else
    %     if blockSize > 1
    %         blockVectorR=blockVectorAX - ...
    %             blockVectorBX*spdiags(lambda,0,blockSize,blockSize);
    %     else
    %         blockVectorR = blockVectorAX - blockVectorBX*lambda;
    %     end
    blockVectorR = blockVectorAX - ...
        bsxfun(@times,blockVectorBX,lambda');
end
if hasConstraints
    for projPass = 1:2
        projCoeffR = mygather(blockVectorQC'*blockVectorR);
        if issparse(blockVectorR) && issparse(blockVectorQC) && isa(projCoeffR, 'double')
            blockVectorR = blockVectorR - blockVectorQC*sparse(projCoeffR);
        else
            blockVectorR = blockVectorR - blockVectorQC*projCoeffR;
        end
    end
    clear projCoeffR projPass
end
residualNorms=mygather(full(sqrt(sum(conj(blockVectorR).*blockVectorR)')));
%As SciPy warns then, the returned eigenpairs fail if any of their
%residual norms exceeds the tolerance (or is NaN), even if the iterations
%converged, or if the final Rayleigh-Ritz step is skipped
failureFlag = double(~finalRayleighRitz || ...
    ~all(residualNorms <= residualTolerance));
%The histories end with the final postprocessing step, as in SciPy
lambdaHistory(1:blockSize,iterationNumber+1) = mygather(lambda);
residualNormsHistory(1:blockSize,iterationNumber+1) = ...
    mygather(residualNorms);
if verbosityLevel
    fprintf('Final Eigenvalues lambda %17.16e \n',mygather(lambda));
    fprintf('Final Residual Norms %e \n',mygather(residualNorms'));
end
if verbosityLevel == 2
    whos
    figure(491)
    semilogy(1:iterationNumber+1,...
        abs(residualNormsHistory(1:blockSize,1:iterationNumber+1))');
    title('Residuals for Different Eigenpairs','fontsize',16);
    ylabel('Euclidean norm of residuals','fontsize',16);
    xlabel('Iteration number','fontsize',16);
    %axis tight;
    %axis([0 maxIterations+1 1e-15 1e3])
    set(gca,'FontSize',14);
    figure(492);
    semilogy(1:iterationNumber,abs((lambdaHistory(1:blockSize,1:iterationNumber)-...
        repmat(mygather(lambda),1,iterationNumber)))');
    title('Eigenvalue errors for Different Eigenpairs','fontsize',16);
    ylabel('Estimated eigenvalue errors','fontsize',16);
    xlabel('Iteration number','fontsize',16);
    %axis tight;
    %axis([0 maxIterations+1 1e-15 1e3])
    set(gca,'FontSize',14);
    drawnow;
end
varargout(1)={failureFlag};
varargout(2)={lambdaHistory(1:blockSize,1:iterationNumber+1)};
varargout(3)={residualNormsHistory(1:blockSize,1:iterationNumber+1)};
end

function skewed = is_skewed(gram)
%IS_SKEWED True if the Gram matrix gram of a Hermitian operator is not
%Hermitian beyond sqrt(eps), relative to the norm of its Hermitian part,
%both in the Frobenius norm. As norm(gram+gram','fro')^2 equals
%4*norm(gram,'fro')^2-norm(gram-gram','fro')^2, this needs only one
%temporary and two norms, the cheapest test in MATLAB and Octave.
skew = gram - gram';
e = eps(class(gram));
skewed = norm(skew,'fro')^2*(1+e) > 4*e*norm(gram,'fro')^2;
end

function flag = ill_conditioned_factor(cholFactor)
%ILL_CONDITIONED_FACTOR True if the Cholesky factor of a Gram matrix is too
%ill-conditioned to orthonormalize its columns, gh-27325 (SciPy's
%_ill_conditioned_factor). Cholesky can pass on a numerically singular Gram
%matrix, and the triangular solve then turns rounding errors into new
%directions, as when the iterations run out of space. The
%orthonormalization by the factor is invariant to the scaling of the
%columns, so the factor is tested with its columns scaled to unit norm, as
%the factor of the Gram matrix with unit diagonal: true if its reciprocal
%1-norm condition number by rcond is at most eps^(1/3), i.e., about
%eps^(-2/3) for the scaled Gram matrix, where the orthonormalization by the
%factor loses about eps^(1/3) of orthogonality. rcond factors the matrix
%again, O(m^3) for m columns, still little next to eig in rayleigh_ritz;
%normest1 would change the random number stream, and the second output of
%linsolve is no condition estimate.
cholFactor = full(cholFactor);
d = sqrt(sum(abs(cholFactor).^2, 1));
if ~all(isfinite(d)) || any(d == 0)
    flag = true;
    return
end
flag = ~(rcond(bsxfun(@rdivide, cholFactor, d)) > ...
    eps(class(cholFactor))^(1/3));
end

function [V, BV, AV] = b_orthonormalize_reduce(gram, V, BV, AV, X, BX, ...
    QC, Y, coordBY, AY, checkHermitian, mygather)
%B_ORTHONORMALIZE_REDUCE B-orthonormalize the numerically independent part
%of V, whose B-orthonormalization by Cholesky failed, given gram = V'*B*V,
%gh-27325 (SciPy's _b_orthonormalize_reduce). With D the B-norms of the
%columns of V, and w and Q the eigenvalues and eigenvectors of
%D^-1*gram*D^-1, the columns of V*T, with T = D^-1*Q*w^(-1/2) for w above
%eps times the largest, are B-orthonormal up to rounding errors, which T
%amplifies by up to eps^(-1/2). A column of V*T that was mostly rounding
%errors is dropped too: one whose squared B-norm, times its w, is at most
%eps times the largest w. V*T is then projected onto the constraints, if
%QC is not empty (with Y and coordBY if operatorB is given), as T amplifies
%the rounding errors in their span too, B-orthogonalized against X, if not
%empty, and B-orthonormalized by Cholesky, checked as in the loop; if that
%fails, the reduction is repeated once. BV (empty without operatorB) and
%AV (if not empty, then with AY) are transformed alike. With
%checkHermitian, V is dropped if V'*B*V is not Hermitian after T, which
%amplifies the drift of a B*V updated by the recurrence. Returns V, BV and
%AV with fewer columns, or empty if no column is left. No QR.
hasB = ~isempty(BV);
e = eps(class(gram));
for attempt = 1:2
    gram = (gram + gram')*0.5;
    d = real(diag(gram));
    %positive B-norms only: a negative diagonal entry, from an indefinite
    %operatorB or a drifted B*V, gives no direction
    ok = isfinite(d) & d > 0;
    d(~ok) = 1;
    d = sqrt(d);
    gram = gram ./ (d*d');
    gram(~ok, :) = 0;
    gram(:, ~ok) = 0;
    if ~any(ok) || ~all(isfinite(gram(:)))
        break
    end
    [Q, w] = eig((gram + gram')*0.5);
    [w, order] = sort(real(diag(w)));
    Q = Q(:, order);
    keep = w > e*w(end);
    if ~(w(end) > 0) || ~any(keep)
        break
    end
    T = bsxfun(@rdivide, bsxfun(@rdivide, Q(:, keep), sqrt(w(keep))'), d);
    V = V*T;
    if hasB
        BV = BV*T;
    end
    if ~isempty(AV)
        AV = AV*T;
    end
    if ~isempty(QC)
        if hasB
            alpha = coordBY'*mygather(full(QC'*V));
            V = V - Y*alpha;
            BV = BV - QC*(coordBY*alpha);
        else
            alpha = mygather(full(QC'*V));
            V = V - QC*alpha;
        end
        if ~isempty(AV)
            AV = AV - AY*alpha;
        end
    end
    if ~isempty(X)
        if hasB
            coef = mygather(full(BX'*V));
            V = V - X*coef;
            BV = BV - BX*coef;
        else
            V = V - X*mygather(full(X'*V));
        end
    end
    if hasB
        gram = mygather(full(V'*BV));
    else
        gram = mygather(full(V'*V));
    end
    if checkHermitian && is_skewed(gram)
        break
    end
    good = w(keep).*real(diag(gram)) > e*w(end);
    if ~any(good)
        break
    end
    if ~all(good)
        V = V(:, good);
        if hasB
            BV = BV(:, good);
        end
        if ~isempty(AV)
            AV = AV(:, good);
        end
        gram = gram(good, good);
    end
    [U, cholFlag] = chol((gram + gram')*0.5);
    if cholFlag == 0 && ~ill_conditioned_factor(U)
        V = V/U;
        if hasB
            BV = BV/U;
        end
        if ~isempty(AV)
            AV = AV/U;
        end
        return
    end
    %repeat the reduction, with gram for the new V
end
V = V(:, []);
BV = BV(:, []);
AV = AV(:, []);
end

function [coord,lambda] = rayleigh_ritz(gramA,cholB,count)
%RAYLEIGH_RITZ The count smallest eigenpairs of gramA*coord =
%gramB*coord*diag(lambda) from the Cholesky factor cholB of gramB =
%cholB'*cholB, computed as LAPACK sygv does: lambda is ascending and
%coord'*gramB*coord = I. Not eig(gramA,gramB): it would factor gramB again,
%does not promise ascending eigenvalues, and if gramB is not positive
%definite it silently switches to QZ, even with the 'chol' flag.
gramA = (cholB'\gramA)/cholB;
gramA = (gramA+gramA')*0.5;
[coord,gramA] = eig(gramA);
[lambda,order] = sort(real(diag(gramA)));
lambda = lambda(1:count);
coord = cholB\coord(:,order(1:count));
end

function check_output_size(output, inputSize, operatorName)
%CHECK_OUTPUT_SIZE Error unless an operator kept the size of its input.
if ~isequal(size(output), inputSize)
    error('BLOPEX:lobpcg:OperatorOutputSize',...
        '%s returned a %i-by-%i array for a %i-by-%i input.',operatorName,...
        size(output,1),size(output,2),inputSize(1),inputSize(2));
end
end
