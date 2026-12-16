"""Run scipy.sparse.linalg.lobpcg for benchmark_lobpcg_solvers.m.

Usage:
    python scipy_lobpcg_runner.py INPUT.mat OUTPUT.mat
    python scipy_lobpcg_runner.py --version

INPUT.mat holds the problem written by benchmark_lobpcg_solvers.m: problem
('mikota', 'sakurai', or 'sakurai_inverse'), the sparse matrices A and B
(B empty if none), the initial vectors X, tol, and maxiter. Each problem is
set up as in SciPy's benchmarks/benchmarks/sparse_linalg_lobpcg.py:

* mikota: K x = lambda M x with the preconditioner given by the float32
  banded Cholesky factor of K, largest=False;
* sakurai: the Sakurai matrix itself, largest=False;
* sakurai_inverse: the inverse of the Sakurai matrix applied with its
  float64 banded Cholesky factor, largest=True.

OUTPUT.mat receives the eigenvalues of the original problem, both histories
(one row per Rayleigh-Ritz step, as returned by lobpcg), the setup and solver
times measured here, and the SciPy version.
"""
import sys
import time
import warnings

import numpy as np
import scipy
from scipy.io import loadmat, savemat
from scipy.linalg import cho_solve_banded, cholesky_banded
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import lobpcg


def upper_banded(matrix, bandwidth):
    """Upper banded storage of a symmetric matrix, as cholesky_banded expects."""
    banded = np.zeros((bandwidth + 1, matrix.shape[0]))
    for offset in range(bandwidth + 1):
        banded[bandwidth - offset, offset:] = matrix.diagonal(offset)
    return banded


def run(input_path, output_path):
    data = loadmat(input_path)
    problem = str(data['problem'][0])
    matrix_a = csc_matrix(data['A'])
    matrix_b = csc_matrix(data['B']) if data['B'].size else None
    initial = np.asarray(data['X'], dtype=np.float64)
    tol = float(data['tol'].item())
    maxiter = int(data['maxiter'].item())

    setup_start = time.perf_counter()
    if problem == 'mikota':
        factor = cholesky_banded(upper_banded(matrix_a, 1).astype(np.float32))
        operator = matrix_a
        options = dict(B=matrix_b, largest=False,
                       M=lambda x: cho_solve_banded((factor, False), x))
    elif problem == 'sakurai':
        operator = matrix_a
        options = dict(largest=False)
    elif problem == 'sakurai_inverse':
        factor = cholesky_banded(upper_banded(matrix_a, 2))
        operator = lambda x: cho_solve_banded((factor, False), x)
        options = dict(largest=True)
    else:
        raise ValueError(f'unknown problem {problem!r}')
    setup_seconds = time.perf_counter() - setup_start

    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        solve_start = time.perf_counter()
        values, _, lambda_history, residual_history = lobpcg(
            operator, initial, tol=tol, maxiter=maxiter,
            retLambdaHistory=True, retResidualNormsHistory=True, **options)
        solver_seconds = time.perf_counter() - solve_start
    if problem == 'sakurai_inverse':
        values = 1.0 / values

    savemat(output_path, {
        'eigenvalues': np.sort(values).reshape(-1, 1),
        'lambdaHistory': np.array(lambda_history),
        'residualNormsHistory': np.array(residual_history),
        'setupSeconds': setup_seconds,
        'solverSeconds': solver_seconds,
        'scipyVersion': scipy.__version__,
    })


if __name__ == '__main__':
    if sys.argv[1:] == ['--version']:
        print(scipy.__version__)
    elif len(sys.argv) == 3:
        run(sys.argv[1], sys.argv[2])
    else:
        sys.exit(__doc__)
