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
import os
import sys
import time
import warnings

# One OpenBLAS thread, set before NumPy and SciPy load their OpenBLAS copies.
# On a 16-CPU Windows machine, the threaded OpenBLAS 0.3.27 bundled with
# NumPy 2.0.0, and the copy bundled with SciPy 1.13.1, returned wrong
# products of a tall block and a small square matrix, such as X @ inv(R) in
# lobpcg, with relative errors near 1, when other processes kept the CPUs
# busy, and lobpcg then broke down at random. With one thread, no product was
# ever wrong, nor with the threaded OpenBLAS of NumPy 2.1.3, 2.2.6 or 2.4.6
# or of SciPy 1.17.1. The default benchmark problems (n <= 2048, m <= 10) are
# too small for OpenBLAS to thread anyway; larger ones are not.
os.environ['OPENBLAS_NUM_THREADS'] = '1'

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
        # steps-by-m also for m = 1, where SciPy's entries are scalars
        'lambdaHistory': np.asarray(lambda_history).reshape(
            len(lambda_history), -1),
        'residualNormsHistory': np.asarray(residual_history).reshape(
            len(residual_history), -1),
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
