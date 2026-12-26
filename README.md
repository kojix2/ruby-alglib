# ruby-alglib

[![test](https://github.com/kojix2/ruby-alglib/actions/workflows/ci.yml/badge.svg)](https://github.com/kojix2/ruby-alglib/actions/workflows/ci.yml)
[![Gem Version](https://badge.fury.io/rb/alglib4.svg)](https://badge.fury.io/rb/alglib4)
[![Lines of Code](https://img.shields.io/endpoint?url=https%3A%2F%2Ftokei.kojix2.net%2Fbadge%2Fgithub%2Fkojix2%2Fruby-alglib%2Flines)](https://tokei.kojix2.net/github/kojix2/ruby-alglib)

- [ALGLIB](https://www.alglib.net/) for Ruby.
- Ruby bindings for the 1,510 functions and types documented in the reference and declared in the public headers of ALGLIB C++ Free Edition 4.08.0.

## Installation

Ruby 3.1 or later and a C++ compiler are required.

From source code:

```sh
git clone https://github.com/kojix2/ruby-alglib
cd ruby-alglib
bundle install
rake ext:alglib # Extract the pinned Free Edition into vendor/alglib/4.08.0.
rake compile
rake install
```

- Note that the license of ALGLIB Free Edition is GPL or Personal/Academic license.
- If you want to use ALGLIB in a commercial application, you will need to purchase a commercial license.
  - [Can I use ALGLIB Free Edition in a commercial application which runs on server?](https://www.alglib.net/faq.php#6bca163136cda10b16de68704cbea625)
- To build with the Commercial Edition, place its C++ sources in the versioned `vendor/alglib/4.08.0/src` directory.
- Windows is not supported.

## Ruby API

`Alglib` provides entry points for common numerical tasks. Vectors are Ruby arrays and dense matrices are rectangular arrays of rows. The Ruby methods that take whole vectors or matrices validate their dimensions. Matrix solutions keep right-hand sides in columns. The public `Alglib::Raw` module exposes upstream ALGLIB operations, including explicit lengths, reusable buffers, and solver state.

Numerical solvers that return a report use `[result, report]` and return `[nil, report]` when no usable result is available. Incorrect input shapes or options raise Ruby exceptions. Solver-specific reports retain their diagnostic fields.

```ruby
require 'alglib'

solution, report = Alglib.solve_linear([[3, 1], [1, 2]], [9, 8])
solution # => [2.0, 3.0]

spline = Alglib.spline([0, 1, 2], [1, 3, 5])
spline.call(1.25) # => 3.5

tree = Alglib.kd_tree([[0, 0], [1, 1]], tags: [:origin, :other])
tree.nearest([0.2, 0.1]).first.tag # => :origin

rng = Alglib.random_generator(seed: 42)
rng.normal(3)
```

### Common workflows

| Area | Ruby entry points |
| --- | --- |
| Linear algebra | `solve_linear(a, b)` accepts real or complex dense systems with vector or matrix right-hand sides. `sparse_matrix(a)` builds a sparse matrix for a real vector solve. `least_squares(a, b)` fits a real vector and can return a minimum-norm solution for rank-deficient systems. `svd(a)` returns a real decomposition with `u`, `singular_values`, and `vt`, plus a report with `success?`. |
| Optimization | Pass an objective block to `minimize_lbfgs(initial)` or `minimize_bounded(initial, lower: ..., upper: ...)` and return `[value, gradient]`. Set `diff_step:` to use a value-only block. Both methods accept `gradient_tolerance:`, `function_tolerance:` for relative changes in the objective, and `step_tolerance:`. `linear_program(cost, ...)` and `quadratic_program(q, linear: ..., ...)` accept optional box bounds and `constraints: { matrix: a, lower: ..., upper: ... }` for bounds on `a * x`. Use `nil` for an open bound. The quadratic term uses the convention `0.5 * xᵀ q x + linearᵀ x`. |
| Root finding | Use `polynomial_roots([-6, 2])` for coefficients in ascending order. Use `solve_nonlinear(initial, jacobian: ...)` with a block returning one residual per equation. The Jacobian has equations in rows and variables in columns. |
| Interpolation and fitting | Build a callable with `spline(x, y, method: :linear)` or use the default natural cubic spline. `interpolate_scattered(points, values)` returns a callable inverse-distance interpolant and a fit report. With `fit_nonlinear_least_squares(features, targets, initial: ...)`, pass a model block receiving the parameters and one feature row. Specify `gradient:` for analytic derivatives or `diff_step:` to set the finite-difference step. Use `step_tolerance:` and `max_iterations:` to set the stopping conditions. |
| Spatial search | Build an index with `kd_tree(points, tags: ...)`. Call `nearest(point, count: 3)` or `within_radius(point, radius: 1.0)`. A neighbor contains its `point`, `distance`, and `tag`. |
| Fast transforms | Use `fft` and `ifft` for a full complex spectrum. Use `convolve`, `correlate`, and `hartley_transform` for the other one-dimensional operations. For a circular operation pass `circular: true`. A correlation lists the nonnegative lags first. |
| Integration and ODEs | Use `integrate(0.0, 1.0) { |x| x**2 }` for finite intervals and `solve_ode([1.0], [0.0, 1.0]) { |y, _t| y }` to integrate a system on a grid. |
| Data analysis | Use `pca(observations)`, `k_means(points, clusters: 2, seed: 42)`, or `hierarchical_clustering(points, clusters: 2)`. With a sparse matrix, pass the number of leading components as `components:` to `pca`. Both clustering results give one cluster index per point in `assignments`. The hierarchical result's `dendrogram_nodes` maps those flat cluster indices to nodes in the native report. `fit_linear_regression`, `fit_logistic_regression`, `fit_random_forest`, and `fit_neural_network` return a predictor and its report. Select `task: :classification` for a forest or neural-network classifier. |
| Statistics | Use `sample_mean`, `sample_variance`, `cov_matrix`, and `t_test`. Pass one sample for a one-sample t-test or two for an independent two-sample t-test. Two samples use Welch's test by default and accept `equal_variance: true` for the pooled test. Access p-values through `two_sided`, `less`, and `greater`. |
| Special functions | Use `gamma_function`, `beta`, `normal_pdf`, `normal_cdf`, `normal_quantile`, `student_t_cdf`, and `student_t_quantile`. |
| Random sampling | Use `random_normal(10)` or `random_uniform(10)` for one-off draws. Both accept `seed:`. Keep a `random_generator(seed: 42)` to replay a sequence of `normal` and `uniform` draws. |

Where provided, `seed:` accepts a nonnegative integer for reproducibility. Omitting it or passing `nil` uses a random seed.

A regressor's `predict` returns its fitted value. A classifier's `predict` returns the original Ruby class label. Calling the classifier with `call` gives the class probabilities in `classes` order.

```ruby
model, report = Alglib.fit_logistic_regression(
  [[-3], [-2], [-1], [1], [2], [3]],
  [:low, :low, :low, :high, :high, :high]
)
model.predict([2]) # => :high
```

## Lower-level usage

### FFT and L-BFGS

```ruby
require 'alglib'

spectrum = Alglib.fft([1.0, 2.0, 3.0, 4.0])
signal = Alglib.ifft(spectrum)

point, report = Alglib.minimize_lbfgs([5.0, -6.0]) do |x|
  a = x[0] - 2.0
  b = x[1] + 3.0
  [a**2 + 2 * b**2, [2 * a, 4 * b]]
end
```

`Alglib::Raw` uses ALGLIB operation names. `fftr1d` returns the full spectrum as an array of `Complex` values. `fftr1dinv(spectrum, n)` accepts the first `n / 2 + 1` frequencies when `n` is supplied. `fftc1d` and `fftc1dinv` update the given array in place, respecting an optional transform length.

For a stateful L-BFGS solve, use `Alglib::Raw.minlbfgscreate(memory, initial)`, `minlbfgssetcond`, `minlbfgsoptimize(state, objective)`, and `minlbfgsresults(state)`. To use numerical differentiation, pass `diff_step:` to `minimize_lbfgs` or create a raw state with `minlbfgscreatef` and return a scalar from the objective. The report exposes `terminationtype`, `iterationscount`, and `nfev`.

At the lower level, `minlbfgsiteration` yields `[:value, point]`, `[:gradient, point]`, or `[:progress, point, value]`. Reply with a scalar value, `[value, gradient]`, or `nil`, respectively. An iteration returning `nil` means the solve is complete. Solvers that batch vector evaluations, such as `minlm` and `minnlc`, yield `[:values, points, parameters]` or a Jacobian request with the same layout. Reply with one evaluation result per point, in order. The parameters slot is `nil` when the request has no parameters.

### Convolution, correlation, and Hartley transforms

Call `Alglib::Raw.convr1d(signal, response)` for real linear convolution, or `convc1d` for complex data. The circular variants return one period of the signal. The inverse convolution methods expect the convolved signal followed by its response. Correlation takes the signal before the pattern and returns nonnegative lags followed by negative lags. The two input lengths default to the respective array sizes.

The `buf` variants write into a reusable `Alglib::Raw::RealTransformBuffer` or `ComplexTransformBuffer` passed after the input arrays. Use `to_a` to read the current result and `capacity` to inspect the retained native storage length.

```ruby
buffer = Alglib::Raw::RealTransformBuffer.new
Alglib::Raw.convr1dbuf([1, 2, 3], [1, -1], buffer)
buffer.to_a # => [1.0, 1.0, 1.0, -3.0]
```

`fhtr1d` and `fhtr1dinv` update their input arrays in place, respecting an optional transform length.

### Numerical integration

```ruby
value, report = Alglib.integrate(0.0, Math::PI) { |x| Math.sin(x) }
report.terminationtype # => 1
```

For endpoint singularities, create a state with `Alglib::Raw.autogksingular(a, b, alpha, beta)` and pass it to `autogkintegrate`. The callable receives `x`, `x - a`, and `b - x`. The two distances come from ALGLIB and retain precision near the endpoints. `autogksmoothw(a, b, max_width)` limits the width of each integration interval.

For stepwise evaluation, `autogkiteration(state)` returns the first request as an array of those same three arguments. Call `autogkiteration(state, value)` with each answer until it returns `nil`. A callback exception leaves its request pending, so the same state can resume with `autogkintegrate`.

The Gauss quadrature generators return `[info, nodes, weights]`. The Gauss–Kronrod generators return `[info, nodes, kronrod_weights, gauss_weights]`. The tabulated Legendre rule returns `[nodes, kronrod_weights, gauss_weights, epsilon]`.

### Ordinary differential equations

```ruby
solution, report = Alglib.solve_ode([1.0], [0.0, 0.5, 1.0]) do |y, _x|
  [y.first]
end
solution.points # => [0.0, 0.5, 1.0]
solution.values.last.first # approximately Math::E
```

Each row of `solution.values` contains the state variables at the corresponding point. Both ascending and descending grids are supported. Set `initial_step:` to choose the starting step length, or leave it at `0.0` for automatic selection. For stepwise evaluation, use `Alglib::Raw.odesolverrkck`, pass each derivative array back to `odesolveriteration`, and read the completed solution with `odesolverresults`. The report exposes the native `terminationtype` and `nfev`.

### One-dimensional splines

```ruby
model = Alglib::Raw.spline1dbuildcubic([0, 1, 2], [0, 1, 4])
model.call(1.5) # => 2.25
Alglib::Raw.spline1ddiff(model, 1.5) # => [2.25, 3.0, 2.0]
```

The builders return a `Spline1DInterpolant`. The linear and Hermite buffer variants reuse an instance passed as an output argument. The cubic grid methods return arrays of values or derivatives in the order of the requested points. To transfer a model, use `spline1dserialize` and `spline1dunserialize` with the ALGLIB text format.

The fitting methods return `[model, report]`. The two legacy penalized variants return `[info, model, report]` and retain the original ALGLIB status code.

### Two- and three-dimensional splines

`spline2dbuildbilinearv` and `spline2dbuildbicubicv` build interpolants from x and y axes and a flat values array. Components are adjacent within a node and the x axis varies fastest. The legacy scalar builders take a matrix with one row per y coordinate. The `missing` builders take a Boolean mask with one entry per node and return `NaN` when a query falls in an affected cell. The `vi` methods select a zero-based output component. Use `spline2dserialize` and `spline2dunserialize` for the ALGLIB text format.

`spline2dbuildhermitev` takes first and mixed derivatives at each node. For `spline2dbuildclampedv`, each of the four boundaries takes `[derivative_order, values]` or `nil` for parabolic termination. Left and right boundaries take x derivatives. Bottom and top take y derivatives. Supply mixed derivatives at the bottom-left, bottom-right, top-left, and top-right corners where two clamped edges meet.

For scattered samples with rows of `[x, y, value, ...]`, use `spline2dbuildercreate` and `spline2dbuildersetpoints`, then call `spline2dfit` to get `[model, report]`. The builder methods select the fitting area, grid, prior term, and least-squares solver.

`spline3dbuildtrilinearv` builds a scalar or vector-valued spline from three grid axes and a flat values array. The components are adjacent within each node, with the x axis varying fastest, followed by y and z. `model.call(x, y, z)` returns a number for a scalar spline and an array for a vector-valued spline. `spline3dcalcv` always returns an array.

### Barycentric and polynomial interpolation

```ruby
model = Alglib::Raw.polynomialbuild([0, 1, 2], [1, 4, 9])
model.call(1.5) # => 6.25
Alglib::Raw.polynomialbar2pow(model) # => coefficients for 1 + 2*x + x**2
```

`barycentricbuildfloaterhormann` builds a rational interpolant with the specified order. The coefficient conversion methods support the power and Chebyshev bases. Weighted fits accept optional value or derivative constraints and return `[model, report]`.

### Parametric curves

The `pspline2build` and `pspline3build` families construct curves in two or three dimensions from ordered coordinate rows. Evaluate the curve with `model.call(t)`, or use the matching `diff` and `diff2` methods for `[point, first_derivative]` and `[point, first_derivative, second_derivative]`. The `parametervalues` methods return each knot's parameter, and `arclength` integrates over a parameter interval.

`parametricrdpfixed` simplifies an ordered curve and returns `[points, original_indices, sections]`. Its optional limits are the maximum number of sections and the error tolerance. The `lstfitpiecewiselinearrdp` and `lstfitpiecewiselinearrdpfixed` variants simplify a graph and return `[x, y, sections]`.

### Linear least squares and logistic curve fitting

`lsfitlinear` and its weighted or constrained variants take the observations and a design matrix and return `[coefficients, report]`. Each design row contains the basis functions evaluated at one observation. Constraint rows contain the coefficient multipliers followed by their required dot product.

For nonlinear least squares, create a fitter with `lsfitcreatef` to use finite differences or `lsfitcreatefg` to supply an analytic gradient. The `wf` and `wfg` variants accept observation weights. Pass a callable to `lsfitfit` that receives `[parameters, argument_row]` as two arguments. The analytic gradient callable receives the same arguments and returns `[value, gradient]`. Read `[coefficients, report]` with `lsfitresults`.

`logisticfit4` and `logisticfit5` fit four- and five-parameter logistic curves and return `[coefficients, report]`. Pass the fitted coefficients to `logisticcalc4` or `logisticcalc5` for evaluation. The `ec` and `45x` fitting methods accept optional constraints on the left and right asymptotes. Pass `nil` for an unconstrained asymptote.

### Sphere fitting

Pass one point per row to `fitspherels`, `fitspheremc`, or `fitspheremi` to fit a least-squares, circumscribed, or inscribed sphere. Each returns `[center, radius]`. The minimum-zone method `fitspheremz` returns `[center, inner_radius, outer_radius]`. `fitspherex` exposes the choice of method and the optimizer settings.

### Inverse-distance weighting

Use `idwbuildercreate(nx, ny)` and `idwbuildersetpoints` with one training point per row. Each row contains `nx` coordinates followed by `ny` observed values. `idwfit` returns `[model, report]`. The default MSTAB search radius is the diagonal of the dataset's bounding box, or `1.0` when the points coincide. Set a custom radius with `idwbuildersetalgomstab`. Evaluate with `model.call(point)` or use `idwgridcalc2v` for two-dimensional input. The `subset` variant takes one Boolean per grid point. `idwcreatecalcbuffer` creates a reusable evaluation buffer associated with its model. During an MSTAB fit, another Ruby thread can read the builder's progress with `idwpeekprogress`.

### Radial basis functions

Create an RBF model with `rbfcreate(nx, ny)` and pass training rows containing `nx` coordinates and `ny` values to `rbfsetpoints`. Choose a construction algorithm if needed, then call `rbfbuildmodel` and check the returned report's `terminationtype`. Evaluate with `model.call(point)` and use `rbfserialize` or `rbfunserialize` for the ALGLIB text format. During a hierarchical build, another Ruby thread can read `rbfpeekprogress` and call `rbfrequesttermination`.

`rbfdiff` returns `[values, jacobian]`. `rbfhess` adds a third array for the Hessians. Derivative entries follow ALGLIB's flat, component-first layout. Buffered evaluation methods write to the arrays you pass in. Recreate a calculation buffer after fitting a replacement model. The `rbfgridcalc2v` and `rbfgridcalc3v` methods return grid values with adjacent output components and the x axis varying fastest. The `subset` variants take one Boolean per grid point.

### KD-tree spatial search

```ruby
raw = Alglib::Raw
tree = raw.kdtreebuildtagged([[0, 0, 10], [1, 1, 20]], [123, 456], 2, 1, 2)
raw.kdtreequeryknn(tree, [0, 0], 1) # => 1
raw.kdtreequeryresultsxy(tree)      # => [[0.0, 0.0, 10.0]]
raw.kdtreequeryresultstags(tree)    # => [123]
```

Each row starts with `nx` coordinates followed by `ny` payload values. Norms `0`, `1`, and `2` select maximum, Manhattan, and Euclidean distance. Setting the trailing `self_match` argument to `false` excludes points at zero distance. Approximate queries take `eps` before `self_match`.

Queries return the number of matches. The `kdtreetsquery*` methods keep results in a request buffer created for the same tree by `kdtreecreaterequestbuffer`. Result methods accept an optional output array and overwrite its leading entries when it fits. The `i` variants return a fresh array sized to the result. Use `kdtreeserialize` and `kdtreeunserialize` to transfer a tree in ALGLIB's text format.

### Matrix factorizations and inverses

```ruby
matrix = [[0.0, 2.0], [3.0, 4.0]]
determinant = Alglib::Raw.rmatrixdet(matrix)
pivots = Alglib::Raw.rmatrixlu(matrix)
report = Alglib::Raw.rmatrixluinverse(matrix, pivots)
```

The LU, Cholesky, and inverse methods update the supplied matrix. Inverse methods return a `MatrixInverseReport` with the native termination code and reciprocal condition estimates. The Hermitian and general complex variants accept Ruby `Complex` entries. Optional dimensions select the leading block, and the `upper` argument selects which triangle is stored for symmetric, Hermitian, or triangular operations.

The `rcond` methods return reciprocal condition numbers. Use the variants for general, triangular, symmetric or Hermitian positive definite, LU-factorized, and Cholesky-factorized matrices. `rmatrixrcond2rect` uses the singular values of a rectangular matrix.

The real and complex QR and LQ builders overwrite the supplied arrays with compact factors and return reflector coefficients. Use the matching `unpackq`, `unpackr`, or `unpackl` operations to get the individual factors. `rmatrixsvd` returns `[success, values, u, vt]`; the vector modes select no vectors, economy bases, or full bases. The Hessenberg and real Schur methods expose orthogonal similarity transformations.

`rmatrixbd` stores a compact bidiagonal reduction and returns the two sets of reflector coefficients. Unpack its factors with `rmatrixbdunpackq`, `rmatrixbdunpackpt`, and `rmatrixbdunpackdiagonals`. `rmatrixbdsvd` returns `[success, singular_values, u, c, vt]`. Supply optional seed matrices for the requested vector products.

The symmetric and Hermitian eigenvalue routines return `[success, eigenvalues, eigenvectors]`. Suffix `r` selects eigenvalues in a half-open interval and suffix `i` selects an inclusive range of sorted indices. The real nonsymmetric routine `rmatrixevd` returns separate real and imaginary eigenvalue arrays and separate left and right eigenvector matrices, with the native real and imaginary columns for complex pairs. The tridiagonal and generalized variants support working directly with those forms.

For a few leading eigenpairs of a real symmetric matrix, create an `EigenSubspaceState` and call `eigsubspacesolvedenses` or `eigsubspacesolvesparses`. The out-of-core interface requests a matrix of trial vectors and accepts the matrix product as a reply. Use `eigsubspaceoocstop` for `[eigenvalues, vectors, report]` after the iteration finishes.

The matrix generators return real orthogonal, complex unitary, and general or symmetric/Hermitian matrices with a requested condition number. The left and right generator products update the input matrix. To estimate a CRS matrix's spectral norm, create a `NormEstimatorState`, call `normestimatorestimatesparse`, and read the estimate with `normestimatorresults`.

The low-level matrix copy, transpose, and rank-one update routines use ALGLIB's zero-based offsets. They write only the selected block of the supplied Ruby array and return that array. Offsets and dimensions are checked before calling the native routine.

The low-level products (`gemm`, `gemv`, `syrk`, and `herk`) and triangular block solvers (`trsv` and `trsm`) use the same offset convention. A zero destination coefficient lets a product fill an existing array with unset entries. Complex operations support conjugate transposition where ALGLIB provides it.

The `rmatrixinvupdate*` methods update an existing inverse after a rank-one change to the original matrix. Use `spdmatrixcholeskyupdateadd1` or `spdmatrixcholeskyupdatefix` to update a Cholesky factor. Both buffered variants accept a `CholeskyUpdateBuffer` for reuse across updates.

### Dense linear systems

`rmatrixsolve` and `cmatrixsolve` return `[solution, report]`. Use the `solvem` variants for multiple right-hand sides stored as columns. The LU, mixed, and Cholesky variants reuse factors. Methods ending in `fast` update the supplied right-hand side and return a boolean indicating success. Optional dimensions select the leading block.

`rmatrixsolvels` handles rectangular or rank-deficient least-squares systems and returns a report whose `cx` columns span the kernel.

### Sparse matrix storage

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

### Sparse factorizations

`sparselu` overwrites a CRS matrix with its compact LU factors and returns `[nonsingular, row_pivots, column_pivots]`. `sparsecholesky` and `sparsecholeskyskyline` overwrite the factorized triangle, and `sparsecholeskyp` also returns pivots as `[success, pivots]`.

`sparsecholeskyanalyze` returns `[success, analysis]`. Use `sparsecholeskyfactorize` to obtain `[success, factor, diagonal, pivots]` from that analysis. A failed analysis or factorization returns `nil` for unavailable outputs. `sparsecholeskyreload` reuses the analysis when the numerical entries change and the stored positions of the selected triangle match.

### Direct sparse solvers

```ruby
raw = Alglib::Raw
matrix = raw.sparsecreatecrsfromdense([[4, 2], [2, 10]])
solution, report = raw.sparsespdsolve(matrix, true, [0, -18])
solution                  # => [1.0, -2.0]
report.terminationtype    # => 1
```

`sparsesolve` solves a general square system and `sparsesolvelsreg` solves a regularized least-squares problem. Reuse compact factors with `sparselusolve` or `sparsespdcholeskysolve` for additional right-hand sides. These methods return `[solution, report]`. Inspect `report.terminationtype` before using the solution.

### Iterative sparse solvers

`sparsesolvegmres` and `sparsesolvesymmetricgmres` return `[solution, report]`. For repeated solves, configure a `SparseSolverState` created by `sparsesolvercreate` and retrieve the solution with `sparsesolverresults`.

In out-of-core mode, call `sparsesolveroocstart` with the right-hand side, then call `sparsesolverooccontinue` until it returns false. Request type `0` supplies a trial vector and requires a matrix-vector product via `sparsesolveroocsendresult`. Request type `-1` reports progress and optionally exposes the squared residual through `sparsesolveroocgetrequestdata1`. Retrieve the final solution and report with `sparsesolveroocstop`.

For positive definite systems, use `lincgcreate`, `lincgsolvesparse`, and `lincgresults`. For rectangular least-squares systems, use `linlsqrcreate`, `linlsqrsolvesparse`, and `linlsqrresults`. A running LSQR solve uses a copy of the sparse matrix so another Ruby thread can read its iteration count or request termination.

### Root finding

`polynomialsolve` takes coefficients in ascending degree order and returns the complex roots and a report with the maximum residual.

Create an LM state with `nleqcreatelm(equations, initial)`. Pass two callables to `nleqsolve`. The merit callback returns the sum of squared residuals and the Jacobian callback returns `[residuals, jacobian]`. Retrieve `[solution, report]` with `nleqresults` or supply a reusable output array to `nleqresultsbuf`.

`nleqiteration` also accepts replies directly. It returns `[:merit, x]`, `[:jacobian, x]`, `[:progress, x, merit]`, or `nil` when finished. Advance a progress notification without a reply. Restart the state at a new point with `nleqrestartfrom`.

### Markov chain Monte Carlo

```ruby
raw = Alglib::Raw
state = raw.mcmccreate1([0.0], 0.5)
raw.mcmcsetalgogaussian(state, 4, 1000, [[1.0]], true)
raw.mcmcsetseed(state, 1234)
raw.mcmcrun(state, ->(x) { -0.5 * x.first**2 })
samples, count, report = raw.mcmcresults(state)
```

Each sample row contains the walker coordinates followed by its log likelihood. `mcmcsetxrep` enables the optional progress callback. Read `mcmcresults` or request termination from that callback. Use `mcmcrestart` to start a new sampling session from the current walker population. The stepwise interface returns `[:log_likelihood, point]` or `[:progress, point, value]` and returns `nil` at completion. Supply the computed likelihood to the next call after a likelihood request.

### Supported Statistical Functions

Core descriptive statistics, correlation, and hypothesis tests are also available under their ALGLIB names in `Alglib::Raw`. The raw vector methods accept optional prefix lengths. Raw `rankdata` and `rankdatacentered` update their input matrix, while the Ruby-oriented ranking helpers return the ranked values.

#### Special Functions

- `gamma_function`
- `lngamma`
- `error_function`
- `error_functionc`
- `normal_pdf`
- `normal_cdf`
- `inv_erf`
- `inv_normal_cdf`
- `bivariate_normal_pdf`
- `bivariate_normal_cdf`
- `incomplete_beta`
- `inv_incomplete_beta`
- `student_t_distribution`
- `inv_student_t_distribution`
- `f_distribution`
- `fc_distribution`
- `inv_f_distribution`
- `incomplete_gamma`
- `incomplete_gamma_c`
- `inv_incomplete_gamma_c`
- `chi_square_distribution`
- `chi_square_c_distribution`
- `inv_chi_square_distribution`
- `binomial_distribution`
- `binomial_c_distribution`
- `inv_binomial_distribution`
- `exponential_integralei`
- `exponential_integralen`
- `poisson_distribution`
- `poisson_c_distribution`
- `inv_poisson_distribution`
- `beta`

#### Data Analysis Functions

- `pca_build_basis`
- `Alglib::Raw.pcatruncatedsubspace(data, components)` returns the leading components of a dense data matrix.
- `Alglib::Raw.pcatruncatedsubspacesparse(matrix, components)` accepts a `SparseMatrix`. Both truncated methods return `s2` variances and `v` basis vectors as columns.
- `fisherlda` returns the leading discriminant direction and `fisherldan` returns the full basis as columns. Each sample row ends with its class label.
- `filtersma`, `filterema`, and `filterlrma` update a Ruby array with the simple, exponential, or linear-regression moving average. Pass a sample count to filter only the leading entries.
- `clusterizercreate` initializes hierarchical and k-means clustering. Supply point rows with `clusterizersetpoints` or one triangle of a distance matrix with `clusterizersetdistances`. The hierarchical report supports cuts by cluster count, distance, or correlation, and the k-means report exposes centers and point assignments.
- `lrbuild` and its variants fit linear regression and return `[model, report]`. Each training row ends with its dependent variable. `model.call(features)` predicts a value and `lrunpack` returns the slopes followed by the intercept. The `s` variants accept observation standard deviations and the `z` variants fix the intercept at zero.
- `mnltrainh` fits a multinomial logistic model and returns `[status, model, report]`. `model.call(features)` returns class probabilities. `mnlpack` and `mnlunpack` work with the coefficient matrix, and the `mnl` error methods evaluate predictions on labeled samples.
- `dsoptimalsplit2` finds a binary threshold and its class probabilities. `dsoptimalsplit2fast` returns its training and cross-validation errors followed by the sorted attribute and label arrays.
- `knnbuildercreate` initializes k-nearest-neighbor classification or regression. Supply a dataset with `knnbuildersetdatasetcls` or `knnbuildersetdatasetreg`, then build with `knnbuilderbuildknnmodel`. The model returns class probabilities or predicted values. `knncreatebuffer` creates a reusable evaluation buffer for that model.

#### Random Number Generation

- `random_normal` returns one normal variate. `random_normal(count)` returns an array.

#### 1D Array Functions

- `sample_moments`
- `sample_mean`
- `sample_variance`
- `sample_skewness`
- `sample_kurtosis`
- `sample_adev`
- `sample_median`
- `sample_percentile`
- `cov2`
- `pearson_corr2`
- `spearman_corr2`

#### 2D Array / Matrix Functions

- `cov_matrix`, `pearson_corr_matrix`, and `spearman_corr_matrix` accept optional row and column counts.
- `cov_matrix2`, `pearson_corr_matrix2`, and `spearman_corr_matrix2` accept optional row, first-column, and second-column counts.
- `rank_data` and `rank_data_centered` accept optional row and column counts and return a new matrix.

#### Statistical Tests

- `pearson_correlation_significance`
- `spearman_rank_correlation_significance`
- `jarque_bera_test`
- `f_test`
- `one_sample_variance_test`
- `wilcoxon_signed_rank_test`
- `mann_whitney_u_test`
- `student_test_1`
- `student_test_2`
- `unequal_variance_t_test`

### Example

```ruby
require 'alglib'

# 1D statistics
arr = [1.0, 2.0, 3.0, 4.0]
mean = Alglib.sample_mean(arr)
variance = Alglib.sample_variance(arr)
moments = Alglib.sample_moments(arr) # => { "mean" => ..., "variance" => ..., ... }

# 2D statistics
mat = [[1, 2], [3, 4], [5, 6]]
cov = Alglib.cov_matrix(mat)
corr = Alglib.pearson_corr_matrix(mat)
ranked = Alglib.rank_data(mat)
centered_ranked = Alglib.rank_data_centered(mat)

# Explicit prefix dimensions
cov2 = Alglib.cov_matrix(mat, 3, 2)

# Statistical test
result = Alglib.pearson_correlation_significance(0.8, 10) # => { "bothtails" => ..., ... }
```

### Updating method calls

- Pass dimensions to the corresponding statistics method, for example `cov_matrix(data, rows, columns)` for calls to `cov_matrix_with_size`.
- Use `random_normal` and `random_normal(count)` for calls to `hqrnd_normal` and `hqrnd_normalv(count)`. Use `Alglib::Raw` with `hqrndseed` when you need reproducible samples.
- Pass arrays directly to numerical methods such as `Alglib::Raw.fftr1d(values)`. This replaces calls to the old array converters and their native pointer accessors.

### Testing

Run `bundle exec rake test api:check` after compiling. The tests are grouped by API family. Install R with `Rscript` on the path and install the R packages `jsonlite`, `e1071`, and `DescTools` to run the suite.

Use `RReference.evaluate(code, **inputs)` to compare results with independent R implementations. Pass Ruby vectors and rectangular matrices as inputs. Return a named R list to check several results in a single process. The test helper preserves matrix rows and columns, complex values, and nonfinite numbers. It maps R's missing values to Ruby `nil` and length-one R vectors to Ruby scalars. Existing checks for expected values, numerical invariants, and Ruby API behavior can accompany the R comparison.

## Development

### Binding conventions

Put each native API family under `ext/alglib/bindings/<domain>/` and group families with several files in a subdirectory, such as `data_analysis/neural_network/`. Use the solver or model name to distinguish families with similar operations, as in `bleic.cpp` and `qpx_problem.cpp`. A binding file owns its implementation, associated Ruby types, and registration. Shared implementation stays with the family that owns it. Put domain-independent utilities in `bindings/support/`.

`bindings/extension.cpp` registers binding families by domain. Register a type before bindings that depend on it. Use distinct C++ basenames because mkmf emits one object per basename. The extracted upstream tree lives in `vendor/alglib/<version>/`.

Add ALGLIB operations to `Alglib::Raw` using Ruby arrays for vectors and matrices. Native array conversion is internal. Ruby-oriented methods live under `lib/alglib/` and call the corresponding raw methods. Mirror the binding directory structure under `test/` and record the test paths in `data/api_bindings.tsv`. Document array mutation, output types, and callback contracts against the bundled ALGLIB reference.

Cross-covariance and cross-correlation require matching row counts when the row count is omitted. Pass explicit dimensions to the same method to operate on a prefix.

After fetching ALGLIB, run `bundle exec rake api:coverage` to print the reference anchors, public declarations, Ruby entry points, and associated tests as TSV. The 1,510 entries that appear in both upstream sources have recorded Ruby bindings. The 62 entries labeled `scope-review` are header-only declarations such as C++ array wrappers and runtime utilities. Run `bundle exec rake api:check` after compiling to check for missing documented APIs and verify the recorded entry points against the loaded extension.

### Rice - C++ binding

We use [Rice](https://github.com/ruby-rice/rice) to create Ruby's C++ binding.

### Ruby Gem Release

1. Update the version number in `lib/alglib/version.rb`.
2. Clean up the extracted upstream sources:

```sh
rake ext:clean_alglib
```

3. Download the ALGLIB Free Edition:

```sh
rake ext:alglib
```

4. Publish the `alglib4` gem:

```sh
rake release
```

### Call for committers and owners

This project is looking for a committer and an owner. The original developer, kojix2, is not familiar with the C++ programming language or mathematical calculations. If there is a suitable owner, kojix2 will gladly transfer this project (provided that kojix2 can maintain commit rights).

## License

- ruby-alglib itself (the code in this repository) is distributed under the **MIT** license.
- However, [ALGLIB for C++ Free Edition](https://www.alglib.net/download.php) is under the **GPL 2+** license.
- [The algblib4 gem](https://rubygems.org/gems/alglib4) distributed with the RubyGem server is **GPL 2+** licensed because it contains ALGLIB for C++ Free Edition code.
- Please read [FAQ](https://www.alglib.net/faq.php) carefully before you use ALGLIB to understand what is allowed in the free version.
  - [Can I use ALGLIB Free Edition in a commercial application which runs on server?](https://www.alglib.net/faq.php#6bca163136cda10b16de68704cbea625)
    > You can, but there is at least one reason to buy commercial license. Everything is OK while it is just running on your server. But any action connected with distribution - selling, sublicensing, transferring to someone under nondisclosure agreement - will trigger copyleft clause. So it is safer and more convenient to buy commercial license.
- Theoretically, ruby-alglib should work with the commercial version. That is why it is MIT. But we have not verified this.
