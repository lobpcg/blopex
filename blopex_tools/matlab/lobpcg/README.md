# `lobpcg.m` has moved to ulobpcg

Since 2026-12-23, the MATLAB and GNU Octave `lobpcg.m` of BLOPEX has been developed in [`octaveMATLAB/blopex_lobpcg_m`](https://github.com/ulobpcg/ulobpcg/tree/main/octaveMATLAB/blopex_lobpcg_m) of [ulobpcg/ulobpcg](https://github.com/ulobpcg/ulobpcg). Everything that was in this folder is there:

- [`src/lobpcg.m`](https://github.com/ulobpcg/ulobpcg/blob/main/octaveMATLAB/blopex_lobpcg_m/src/lobpcg.m) and the runnable examples [`src/lobpcg_examples.m`](https://github.com/ulobpcg/ulobpcg/blob/main/octaveMATLAB/blopex_lobpcg_m/src/lobpcg_examples.m);
- the unit tests in [`tests/`](https://github.com/ulobpcg/ulobpcg/tree/main/octaveMATLAB/blopex_lobpcg_m/tests) and the MATLAB/Octave benchmarks in [`benchmarks/`](https://github.com/ulobpcg/ulobpcg/tree/main/octaveMATLAB/blopex_lobpcg_m/benchmarks);
- the [README](https://github.com/ulobpcg/ulobpcg/blob/main/octaveMATLAB/blopex_lobpcg_m/README.md), with the comparison of `lobpcg.m` and SciPy's `lobpcg`.

The SIAM SISC style manuscript *"Toward Efficient and Stable LOBPCG"* is in [`docs/paper`](https://github.com/ulobpcg/ulobpcg/tree/main/docs/paper) of ulobpcg. The files as last developed here are at commit [`47feea0`](https://github.com/lobpcg/blopex/tree/47feea0/blopex_tools/matlab/lobpcg), and their history stays in this repository.

## Revision 4.13

[`lobpcg_Rev_4_13.m`](lobpcg_Rev_4_13.m) is revision 4.13 of `lobpcg.m`, of 16 October 2011, kept here for its history; ulobpcg has [a copy](https://github.com/ulobpcg/ulobpcg/blob/main/octaveMATLAB/blopex_lobpcg_m/src/lobpcg_Rev_4_13.m). Its requirements:

- **Software:** MATLAB or GNU Octave, with no toolbox. Its header says it was tested in MATLAB 6.5 to 7.13 and Octave 3.2.3 to 3.4.2. On 2026-12-24 it also ran in MATLAB R2026b and GNU Octave 10.2.0, and its eigenvalues agreed with those of `eig` on test problems that included a complex Hermitian one, a generalized one, a preconditioner and constraints.
- **Calling it:** the file defines the function `lobpcg`, so call it by its file name, `lobpcg_Rev_4_13(...)`; GNU Octave then warns that the function name does not agree with the file name. To call it `lobpcg`, as the examples in its help text do, save it as `lobpcg.m` in a folder of its own, not on the path with the current `lobpcg.m`. These examples also need `laplacian` from [File Exchange 27279](https://www.mathworks.com/matlabcentral/fileexchange/27279-laplacian-in-1d-2d-or-3d) or, in MATLAB, `delsq(numgrid('S',21))`.
- **Inputs:** an initial block `blockVectorX` of full rank, `n`-by-`blockSize`, with `n` at least 6 and `n - sizeY` at least `5*blockSize`, where `sizeY` is the number of constraints; a Hermitian `operatorA` and a Hermitian positive definite `operatorB`, each a matrix, a function name or a function handle; a positive definite preconditioner `operatorT`, as a function name or a function handle only, not a matrix; functions that take a block of vectors, not only one vector; and constraints `blockVectorY`, if any, of full rank. The optional inputs are recognized by their class and size, not by their position.
- **Memory**, as its help text gives it: 6 blocks the size of `blockVectorX` (9 with `operatorB`), 2 the size of `blockVectorY`, if given, and two square matrices of size `3*blockSize`.
