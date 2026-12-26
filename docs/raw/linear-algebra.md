# Raw linear algebra

See the [Raw API guide](../raw-api.md) for other binding families.

## Matrix factorizations and inverses

```ruby
matrix = [[0.0, 2.0], [3.0, 4.0]]
determinant = Alglib::Raw.rmatrixdet(matrix)
pivots = Alglib::Raw.rmatrixlu(matrix)
report = Alglib::Raw.rmatrixluinverse(matrix, pivots)
```

The LU, Cholesky, and inverse methods update the supplied matrix. Inverse methods return a `MatrixInverseReport` with the native termination code and reciprocal condition estimates. The Hermitian and general complex variants accept Ruby `Complex` entries. Optional dimensions select the leading block, and the `upper` argument selects which triangle is stored for symmetric, Hermitian, or triangular operations.

The `rcond` methods return reciprocal condition numbers. Use the variants for general, triangular, symmetric or Hermitian positive definite, LU-factorized, and Cholesky-factorized matrices. `rmatrixrcond2rect` uses the singular values of a rectangular matrix.

The real and complex QR and LQ builders overwrite the supplied arrays with compact factors and return reflector coefficients. Use the matching `unpackq`, `unpackr`, or `unpackl` operations to get the individual factors. `rmatrixsvd` returns `[success, values, u, vt]`. The vector modes select no vectors, economy bases, or full bases. The Hessenberg and real Schur methods expose orthogonal similarity transformations.

`rmatrixbd` stores a compact bidiagonal reduction and returns the two sets of reflector coefficients. Unpack its factors with `rmatrixbdunpackq`, `rmatrixbdunpackpt`, and `rmatrixbdunpackdiagonals`. `rmatrixbdsvd` returns `[success, singular_values, u, c, vt]`. Supply optional seed matrices for the requested vector products.

The symmetric and Hermitian eigenvalue routines return `[success, eigenvalues, eigenvectors]`. Suffix `r` selects eigenvalues in a half-open interval and suffix `i` selects an inclusive range of sorted indices. The real nonsymmetric routine `rmatrixevd` returns separate real and imaginary eigenvalue arrays and separate left and right eigenvector matrices, with the native real and imaginary columns for complex pairs. The tridiagonal and generalized variants support working directly with those forms.

For a few leading eigenpairs of a real symmetric matrix, create an `EigenSubspaceState` and call `eigsubspacesolvedenses` or `eigsubspacesolvesparses`. The out-of-core interface requests a matrix of trial vectors and accepts the matrix product as a reply. Use `eigsubspaceoocstop` for `[eigenvalues, vectors, report]` after the iteration finishes.

The matrix generators return real orthogonal, complex unitary, and general or symmetric/Hermitian matrices with a requested condition number. The left and right generator products update the input matrix. To estimate a CRS matrix's spectral norm, create a `NormEstimatorState`, call `normestimatorestimatesparse`, and read the estimate with `normestimatorresults`.

The low-level matrix copy, transpose, and rank-one update routines use ALGLIB's zero-based offsets. They write only the selected block of the supplied Ruby array and return that array. Offsets and dimensions are checked before calling the native routine.

The low-level products (`gemm`, `gemv`, `syrk`, and `herk`) and triangular block solvers (`trsv` and `trsm`) use the same offset convention. A zero destination coefficient lets a product fill an existing array with unset entries. Complex operations support conjugate transposition where ALGLIB provides it.

The `rmatrixinvupdate*` methods update an existing inverse after a rank-one change to the original matrix. Use `spdmatrixcholeskyupdateadd1` or `spdmatrixcholeskyupdatefix` to update a Cholesky factor. Both buffered variants accept a `CholeskyUpdateBuffer` for reuse across updates.

## Dense linear systems

`rmatrixsolve` and `cmatrixsolve` return `[solution, report]`. Use the `solvem` variants for multiple right-hand sides stored as columns. The LU, mixed, and Cholesky variants reuse factors. Methods ending in `fast` update the supplied right-hand side and return a boolean indicating success. Optional dimensions select the leading block.

`rmatrixsolvels` handles rectangular or rank-deficient least-squares systems and returns a report whose `cx` columns span the kernel.

## Sparse matrix storage

```ruby
raw = Alglib::Raw
matrix = raw.sparsecreate(3, 3)
matrix[0, 2] = 7.0
raw.sparseconverttocrs(matrix)
raw.sparsegetcompressedrow(matrix, 0) # => [[2], [7.0]]
```

Sparse matrices support hash, compressed row storage (CRS), and skyline (SKS) formats. `sparsecreatecrs` takes the number of stored entries in each row. Populate them in row and column order with `sparseset` or `[]=` before reading the matrix. Update a stored entry in a completed CRS matrix with `sparserewriteexisting`. Use `sparsecreatecrsfromdense` to convert a dense array of rows, or `sparsecreatecrsempty` and `sparseappendcompressedrow` to build a CRS matrix one row at a time.

Copy and creation methods return a `SparseMatrix`. Buffered variants take a destination `SparseMatrix` and reuse its storage. `sparsegetcompressedrow` returns the column indices and values, including explicitly stored zeros. `sparseenumerate` returns stored `[row, column, value]` triples.

Use `sparsemv` or `sparsemm` to multiply a CRS or SKS matrix by a Ruby vector or matrix. The `sparsemtv` and `sparsemtm` variants multiply by its transpose. `sparsegemv` updates a subvector of its output array, and `sparsetrsv` replaces the leading entries of the right-hand side with the solution. The row and column scaling methods update the sparse matrix.

## Sparse factorizations

`sparselu` overwrites a CRS matrix with its compact LU factors and returns `[nonsingular, row_pivots, column_pivots]`. `sparsecholesky` and `sparsecholeskyskyline` overwrite the factorized triangle, and `sparsecholeskyp` also returns pivots as `[success, pivots]`.

`sparsecholeskyanalyze` returns `[success, analysis]`. Use `sparsecholeskyfactorize` to obtain `[success, factor, diagonal, pivots]` from that analysis. A failed analysis or factorization returns `nil` for unavailable outputs. `sparsecholeskyreload` reuses the analysis when the numerical entries change and the stored positions of the selected triangle match.

## Direct sparse solvers

```ruby
raw = Alglib::Raw
matrix = raw.sparsecreatecrsfromdense([[4, 2], [2, 10]])
solution, report = raw.sparsespdsolve(matrix, true, [0, -18])
solution                  # => [1.0, -2.0]
report.terminationtype    # => 1
```

`sparsesolve` solves a general square system and `sparsesolvelsreg` solves a regularized least-squares problem. Reuse compact factors with `sparselusolve` or `sparsespdcholeskysolve` for additional right-hand sides. These methods return `[solution, report]`. Inspect `report.terminationtype` before using the solution.

## Iterative sparse solvers

`sparsesolvegmres` and `sparsesolvesymmetricgmres` return `[solution, report]`. For repeated solves, configure a `SparseSolverState` created by `sparsesolvercreate` and retrieve the solution with `sparsesolverresults`.

In out-of-core mode, call `sparsesolveroocstart` with the right-hand side, then call `sparsesolverooccontinue` until it returns false. Request type `0` supplies a trial vector and requires a matrix-vector product via `sparsesolveroocsendresult`. Request type `-1` reports progress and optionally exposes the squared residual through `sparsesolveroocgetrequestdata1`. Retrieve the final solution and report with `sparsesolveroocstop`.

For positive definite systems, use `lincgcreate`, `lincgsolvesparse`, and `lincgresults`. For rectangular least-squares systems, use `linlsqrcreate`, `linlsqrsolvesparse`, and `linlsqrresults`. A running LSQR solve uses a copy of the sparse matrix so another Ruby thread can read its iteration count or request termination.
