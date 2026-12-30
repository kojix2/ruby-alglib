# Ruby API

New to the gem? [Getting started](getting-started.md) shows how to choose a method, shape your data and check the result.

- [Linear algebra](ruby-api.md#linear-algebra) and [sparse matrices](ruby-api.md#sparse-matrices)
- [Optimization](ruby-api.md#optimization) and [root finding](ruby-api.md#root-finding)
- [Interpolation and curve fitting](ruby-api.md#interpolation-and-curve-fitting) and [spatial search](ruby-api.md#spatial-search)
- [Fast transforms](ruby-api.md#fast-transforms) and [integration and differential equations](ruby-api.md#integration-and-ordinary-differential-equations)
- [Data analysis](ruby-api.md#data-analysis) and [time series](ruby-api.md#time-series)
- [Random sampling](ruby-api.md#random-sampling), [statistics](ruby-api.md#statistics) and [special functions](ruby-api.md#special-functions-and-distributions)

## Inputs and results

Load the library with `require 'alglib'`. Call the methods below on `Alglib` unless the example shows a model or generator as the receiver. Pass vectors as arrays and dense matrices as rectangular arrays of rows. Methods that take a complete vector or matrix validate its dimensions.

For [Numo and MemoryView](numo.md) inputs, ordinary array results remain the default. Selected solvers, decompositions and transforms also support `output: :numo`.

Real-valued inputs accept `Integer`, `Float`, `Rational`, and `BigDecimal`. Load the `bigdecimal` gem to construct `BigDecimal` values. A custom real `Numeric` value can provide `to_f`. Dense linear solves, FFTs, convolution, and correlation also accept `Complex` with supported real components. Integer parameters such as dimensions, iteration counts, and seeds require `Integer`.

ALGLIB computes in native double precision. Real floating-point results are `Float`, and complex results have `Float` components. Nonfinite values generally raise `ArgumentError`. Methods with open bounds can take explicit infinities. `normal_quantile` and `student_t_quantile` return infinities at probabilities `0` and `1` and raise `FloatDomainError` if a positive tail probability rounds to zero.

Transforms, spline evaluation, prediction, spatial search, and t-tests raise `FloatDomainError` if they produce nonfinite results from finite inputs.

Most solvers with reports return `[result, report]`. When no usable result is available, they return `[nil, report]`. Malformed inputs raise Ruby exceptions. Reports retain solver-specific diagnostics.

Numerical overflow is reported with `terminationtype == -8` where the solver exposes a termination code. SVD and the fitted model reports for linear regression, random forests, neural networks, and inverse-distance weighting expose `success?`. For radial basis functions, check the returned model and read `report.terminationtype` for the solver status. PCA raises `FloatDomainError` if its variances or basis contain a nonfinite value.

Use [Alglib::Raw](raw-api.md) to choose individual ALGLIB operations, work with explicit array prefixes, or manage solver state and buffers. You can pass the sparse matrix from `Alglib.sparse_matrix` or the interpolant from `Alglib.spline` directly to matching `Raw` operations.

For GVL behavior, progress, cancellation, and Ractor restrictions, see [Threads and Ractors](concurrency.md).

## Linear algebra

`solve_linear(matrix, rhs)` accepts real or complex dense systems with vector or matrix right-hand sides. Multiple right-hand sides and solutions are stored in columns. `sparse_matrix(matrix)` builds a sparse matrix that `solve_linear` accepts with a real vector.

`least_squares(matrix, rhs, threshold: 0.0)` handles real rectangular systems with one right-hand side and can return a minimum-norm solution for rank-deficient systems. `svd(matrix, vectors: :economy)` returns a decomposition with `u`, `singular_values`, and `vt`, plus a report with `success?`. Choose `vectors: :none` for singular values only or `vectors: :full` for full bases.

### Matrix operations and decompositions

`multiply(a, b, transpose: false)` computes a matrix-vector or matrix-matrix product. Transposition applies to the left operand without conjugation. `determinant(a)` returns a scalar. `inverse(a)` returns `[matrix, report]`. The input arrays are preserved.

```ruby
a = [[4, 2], [2, 5]]
lu = Alglib.lu(a)
lu.determinant # => 16.0
x, report = lu.solve([8, 12]) # x is approximately [1, 2]
inverse, report = lu.inverse
qr = Alglib.qr(a)
reconstructed = Alglib.multiply(qr.q, qr.r)
```

| Method | Result |
| --- | --- |
| `lu(a)` | Reusable compact `factors` and row-swap `pivots`. Square systems support `solve`, `inverse` and `determinant`. |
| `qr(a)`, `lq(a)` | Factors `q`, `r` or `l`, `q`. Use `economy: false` for square Q. |
| `cholesky(a, upper: false)` | Triangular factor of a symmetric or Hermitian positive definite matrix, or `nil` on failure. |
| `solve_positive_definite(a, rhs)` | Solution and report. Reuse a Cholesky factor with `solve_cholesky(factor, rhs)` or `inverse_cholesky(factor)`. Pass `upper: true` for an upper factor. |
| `tridiagonal(a)` | Orthogonal or unitary `q`, real `diagonal` and `off_diagonal` for a symmetric or Hermitian matrix. |
| `solve_triangular(a, rhs, upper: true)` | Solution using one triangle. Supports `unit:` and `transpose:`. |
| `condition_number(a)`, `reciprocal_condition_number(a)` | Use `norm: 1` (default), `:infinity`, or `2`. The 2-norm supports real rectangular matrices. |
| `hessenberg(a)`, `schur(a)` | Reduced real matrix and orthogonal basis. A failed Schur reduction returns two nils. |
| `bidiagonal(a)` | `q`, `diagonal`, `off_diagonal`, `upper`, `pt`. |
| `rank_one_update(a, u, v)` | A + u vᵀ. `update_inverse(inverse, u, v)` updates a real inverse for the same change. |
| `update_cholesky(factor, u)` | Updated real factor after adding u uᵀ. Pass `upper: true` for an upper factor. |
| `random_orthogonal(n)`, `random_matrix(n, condition: 5)` | Square matrices. Use `complex: true` for complex entries. Conditioned matrices support `kind: :general`, `:symmetric` (Hermitian for complex entries) or `:positive_definite`. |

`eigen(a)` returns `[result, report]`. Read `result.values` and the columns of `result.vectors`. General real matrices can have complex eigenpairs. For symmetric or Hermitian input, select sorted indices with `indices: [first, last]` (inclusive, zero-based) or eigenvalues in `(lo, hi]` with `interval: [lo, hi]`. For a real symmetric generalized problem A x = λ B x use `metric: b` with B positive definite. `tridiagonal_eigen(diagonal, off_diagonal)` accepts the same subset options. Use `vectors: false` for values only.

For a positive definite matrix, use `positive_definite: true` with `inverse` or `determinant`. `lu.solve(b, original: a)` enables iterative refinement. Both the LU factor and the module expose `reciprocal_condition_number`. The module also accepts `kind: :triangular`, `:positive_definite` or `:cholesky`. Specify `upper: true` for upper factors and `unit: true` for an implicit unit diagonal in a triangular matrix.

| Method | Result |
| --- | --- |
| `gram_matrix(a)` | Row inner products, conjugating the second row for complex data. |
| `symmetric_matrix(a, upper: true)` | A fresh symmetric matrix from one real triangle. |
| `symmetric_multiply(a, x)`, `quadratic_form(a, x)` | A x and xᵀ A x. Read the upper triangle of a real dense or sparse matrix by default. |
| `triangular_inverse(a, upper: true)` | Inverse and report. |
| `cholesky_determinant(factor)` | Determinant of the original real matrix. |
| `fix_cholesky(factor, [i])` | Updated real factor with row and column i of the original matrix replaced by the corresponding identity row and column. |
| `bidiagonal_svd(d, e, upper: true)` | SVD and report from the diagonal and off-diagonal. Use `vectors: false` to skip singular vectors. |

### Sparse matrices

```ruby
a = Alglib.sparse_from_entries(2, 2, [[0, 0, 4], [0, 1, 2], [1, 0, 2], [1, 1, 5]])
x, report = Alglib.solve_sparse(a, [8, 12], method: :cg)
factor = Alglib.factor_sparse(a, method: :cholesky)
y, report = factor.solve([4, 2]) if factor.success?
```

Entries are zero-based triples. Repeated entries add. Use `sparse_entries(a)`, `dense_matrix(a)`, `sparse_transpose(a)` or `scale_sparse(a, rows: r, columns: c)` to inspect or transform the matrix. Either set of scale factors may be omitted. `multiply` accepts a sparse left operand.

`solve_sparse` takes one real right-hand side and supports `:lu`, `:cholesky`, `:gmres`, `:symmetric_gmres` and `:cg`. Use `tolerance:` and `max_iterations:` with iterative solvers. Cholesky and CG require positive definite systems. Symmetric sparse methods read the upper triangle. `factor_sparse` supports LU and Cholesky. `sparse_least_squares(a, b, regularization: 0.0)` runs LSQR. `spectral_norm(a, seed: 42)` estimates the largest singular value. `leading_eigen(a, count: k)` returns leading eigenpairs and a report for a real symmetric dense or sparse matrix.

Use `sparse_format(a)` and `convert_sparse(a, format: :skyline)` to inspect and copy between `:crs`, `:hash` and `:skyline`. Read a row as a hash with `sparse_row(a, i)`, a value with `sparse_fetch(a, i, j, default)` or the full diagonal with `sparse_diagonal(a)`. The default for absent entries is zero. `equilibrate_sparse(a)` returns a scaled copy and two vectors that reconstruct the original via `scale_sparse`.

GMRES and CG accept `initial:`. CG also takes `preconditioner: :unit` or `:diagonal` and a `residual_update:` frequency. Use `method: :skyline` for skyline Cholesky. `sparse_least_squares` supports diagonal preconditioning or `method: :direct` with positive regularization. `pivoted_cholesky(a)` returns a sparse factor and pivots. `sparse_triangular_multiply(a, x, upper: true)` supports `unit:` and `transpose:`. For related symmetric matrices of equal order, `leading_eigen_series(matrices, count: k)` reuses the last subspace and returns one pair of eigenpairs and report per matrix.

## Optimization

Pass a block to `minimize_lbfgs(initial)` or `minimize_bounded(initial, lower: ..., upper: ...)`. The block returns `[value, gradient]`. With `diff_step:`, the block returns only the value and the solver estimates derivatives. Both methods take `gradient_tolerance:`, `function_tolerance:` for relative changes in the objective, `step_tolerance:`, and `max_iterations:`.

```ruby
point, report = Alglib.minimize_lbfgs([5.0, -6.0]) do |x|
  a = x[0] - 2.0
  b = x[1] + 3.0
  [a**2 + 2 * b**2, [2 * a, 4 * b]]
end
```

`linear_program(cost, ...)` and `quadratic_program(q, linear: ..., ...)` accept box bounds through `lower:` and `upper:`. Pass `constraints: { matrix: a, lower: ..., upper: ... }` to bound `a * x`. Use `nil` for an open bound. The quadratic objective is `0.5 * xᵀ q x + linearᵀ x`.

Both programs accept sparse constraint matrices. Linear programs offer `method: :simplex` or `:interior_point`. Quadratic programs accept dense or sparse Q, `initial:`, `method: :dense` or `:sparse`, and `quadratic_constraints:` as an array of hashes with `matrix:`, optional `linear:`, and `lower:` and/or `upper:`. Each constraint bounds an expression with the same half-quadratic convention as the objective.

Programs accept variable scales via `scale:`. For quadratic programs, `scale: :auto` uses diagonal scaling and `origin:` shifts the objective. Other method choices include `:hybrid`, `:dense_ipm`, `:sparse_ipm`, `:quick`, `:sparse_equality` and `:augmented_lagrangian`. Use the default or a general interior point solver for cones.

```ruby
# Require |x[0]| <= x[1].
point, report = Alglib.quadratic_program(
  [[2, 0], [0, 2]], linear: [-4, 2], cones: [{ indices: [0, 1] }]
)
```

Each cone takes coordinates in `indices:` order with optional `multipliers:` and `offsets:`. The Euclidean norm of all but the last coordinate, including an optional constant `theta:`, must be at most the last coordinate. For a power cone, supply `powers:`. The final coordinates raised to those powers form a product on the right. For example, `indices: [0, 1, 2], powers: [0.5, 0.5]` requires |x₀| ≤ √(x₁ x₂) with nonnegative x₁ and x₂.

### Choosing an optimizer

`minimize_cg` and `minimize_constrained` use the same block and stopping conditions as `minimize_lbfgs`. The constrained solver (BLEIC) accepts bounds and a dense `constraints:` hash as above. `minimize_bounded` also supports `method: :active_set` with analytic gradients.

```ruby
point, report = Alglib.minimize_constrained(
  [0, 0], constraints: { matrix: [[1, 1]], upper: [2] }, diff_step: 1e-5
) { |x, y| (x - 2)**2 + (y - 2)**2 }

point, report = Alglib.minimize_least_squares([0, 0], residuals: 2) do |x, y|
  [x - 1, y + 2]
end
```

`minimize_least_squares` minimizes a sum of squares. The default Levenberg–Marquardt method uses finite differences or a separate `jacobian:` callable returning one row per residual. The derivative-free methods `:dfolsa` and `:two_point` accept box bounds.

For nonlinear constraints, pass `nonlinear: { lower: [...], upper: [...] }`. Return an array with the objective first, then one value per constraint in bound order. A scalar suffices for a single unconstrained objective with numerical derivatives. Use a dense Jacobian with one row per returned value for analytic derivatives.

```ruby
point, report = Alglib.minimize_nonlinear([0.5], nonlinear: { upper: [1] }) do |(x)|
  [(x - 2)**2, x**2]
end
```

| Method | Block and options |
| --- | --- |
| `minimize_nonlinear(initial)` | SQP or `method: :interior_point`. With `diff_step: nil`, return `[values, jacobian]`. |
| `minimize_nonsmooth(initial)` | After the objective, return `equalities:` values constrained to zero, then `inequalities:` values constrained to be nonpositive. Use `diff_step: nil` for analytic derivatives. |
| `minimize_derivative_free(initial, lower: ..., upper: ...)` | Differential evolution with `epochs:`, `population:` and optional `seed:`. Return only values. |
| `minimize_mixed_integer(initial, integers: [0], lower: ..., upper: ...)` | Zero-based integer variable indices. Return `[values, jacobian]`. |
| `minimize_multiobjective(initial, objectives: 2, front_size: 20)` | Return all objectives before constraint values. Use `diff_step: nil` for analytic derivatives. The result is an array of Pareto solutions with `point` and `objectives`. |

### Diagnostics and search controls

```ruby
point, report, checks = Alglib.minimize_lbfgs(
  [3], scale: [2], preconditioner: [2], check_gradient: 1e-4, check_smoothness: true
) { |(x)| [(x - 1)**2, [2 * (x - 1)]] }
checks.report.badgradsuspected # => false
```

L-BFGS, CG, BC, BLEIC and nonlinear constrained minimization accept `scale:`, `max_step:` and these OptGuard checks. Gradient checks require analytic derivatives. Enabling either check adds a third result with a `report` and, for smoothness, `test0` and `test1` details. A `progress:` callable receiving the point and value can return `:stop` to request termination. The first four solvers also accept `preconditioner: :default`, `:scale` or a positive diagonal. L-BFGS also accepts an upper Cholesky factor. Select `:dai_yuan` or `:hybrid` through CG's `method:` or the active-set solver's `cg_method:`.

- Levenberg–Marquardt accepts `acceleration:`, `nonmonotonic_steps:` and analytic Jacobian checks via `check_gradient:`. For numerical derivatives, choose `difference_formula: :forward` or `:central`. These formulas are also available in `fit_nonlinear_least_squares` and `minimize_nonlinear`. The latter adds `:five_point`.
- Nonlinear methods include `:sqp_bfgs`, `:sl1qp`, `:sl1qp_bfgs`, `:gipm`, `:augmented_lagrangian` and derivative-free `:orbit` with `radius:` and `max_evaluations:`. Mark zero-based `linear_variables:` and `hard_constraints:` where applicable.
- Differential evolution accepts `profile: :quick` or `:robust`. A fixed `strategy:` (`:rand_1`, `:best_2`, `:current_to_best_1`) requires `crossover:` and `weight:`. Set L1 and L2 penalties with `penalty: [rho1, rho2]`.
- For mixed integer branch and bound, choose `subsolver: :sqp` or `:interior_point`, `tree: :small` or `:large`, `gap:`, `timeout:` in seconds and `multistarts:`. For a value-only block, use `method: :mivns, budget: 200`. Optional `objective_variables:` and `constraint_variables:` specify an index list for the objective and one list per nonlinear constraint.

## Root finding

`polynomial_roots(coefficients)` takes coefficients in ascending degree order. For example, `polynomial_roots([-6, 2])` finds the root of `2x - 6`.

`solve_nonlinear(initial, jacobian: ...)` takes a block returning one residual per equation. The Jacobian has equations in rows and variables in columns. Use `equations:` when the number of equations differs from the number of variables.

```ruby
roots, report = Alglib.polynomial_roots([-6, 1, 1]) # x² + x − 6
roots.map { |z| z.real.round }.sort # => [-3, 2]

jacobian = ->((x, y)) { [[2 * x, 2 * y], [1, -1]] }
point, report = Alglib.solve_nonlinear([0.5, 0.5], jacobian: jacobian) do |x, y|
  [x**2 + y**2 - 2, x - y]
end
point.map { |v| v.round(5) } # => [1.0, 1.0]
```

## Interpolation and curve fitting

`spline(x, y, method: :cubic)` builds a callable natural cubic spline from x coordinates that remain distinct at the solver's working precision. Other methods are `:linear`, `:monotone`, `:akima`, `:modified_akima`, `:catmull_rom` and `:hermite` (supply `derivatives:`). `spline_derivatives(model, x)` returns the value and first two derivatives. `integrate_spline(model, left, right)` returns a definite integral. `resample_spline(x, y, target, derivatives: 0)` evaluates the natural cubic on a new grid. Set `derivatives:` to 1 or 2 to also return derivative arrays.

`fit_nonlinear_least_squares(features, targets, initial: ...)` takes a model block receiving the parameters and one feature row. Pass `gradient:` for analytic derivatives or `diff_step:` to choose the finite-difference step. Use `step_tolerance:` and `max_iterations:` to set stopping conditions. The result holds the fitted parameters.

The nonlinear fit accepts `weights:`, `lower:`, `upper:` and linear parameter `constraints:` in the same form as BLEIC. `fit_linear_least_squares(design, targets)` accepts optional weights and equality constraints. Each constraint row contains the multipliers followed by the required dot product.

### Interpolating and fitting curves

```ruby
model, report = Alglib.fit_polynomial([0, 1, 2, 3], [1, 4, 9, 16], degree: 2)
model.call(1.5) # approximately 6.25
coefficients = Alglib.polynomial_coefficients(model) # approximately [1, 2, 1]
```

- `interpolate_polynomial(x, y)` fits through the knots. For a regular grid, pass the two endpoints as `x` and choose `grid: :uniform`, `:chebyshev_first` or `:chebyshev_second`.
- `polynomial(coefficients)` uses ascending powers. Both this method and `polynomial_coefficients(model)` use the Chebyshev basis when given `interval: [a, b]`.
- `interpolate_rational(x, y)` takes a Floater–Hormann `order:` or explicit barycentric `weights:`. For rational or polynomial models, `barycentric_derivatives(model, x)` returns the value and first two derivatives.
- `fit_polynomial(x, y, degree: n)`, `fit_rational(x, y, basis: n)` and `fit_spline(x, y, basis: n, method: :cubic)` return a callable and report. Optional `weights:` multiply residuals. Each constraint is `[x, value, order]` with order 0 for a value or 1 for a slope. Spline fits also support `:hermite`. The default `:smooth` fit takes a `penalty:` and no weights or constraints.
- `fit_logistic_curve(x, y, parameters: 4)` takes four or five parameters and optional asymptotes `left:` and `right:`. The returned model exposes `coefficients`.
- `parametric_spline(points)` builds a 2D or 3D curve with `call(t)`, `parameters`, `derivatives(t)`, `tangent(t)` and `arc_length(a, b)`. Choose `:akima`, `:catmull_rom` or `:cubic`, and `parameterization: :uniform`, `:chord` or `:centripetal`. For a closed curve use `periodic: true` and omit the duplicate endpoint.
- `simplify_curve(points, sections: n)` returns retained points, original indices and section count. `simplify_graph(x, y, tolerance: t)` returns simplified x and y arrays and section count. Both support limits by sections or tolerance.
- `fit_sphere(points)` returns center and radius. Choose `:least_squares`, `:circumscribed`, `:inscribed` or `:minimum_zone` (center, inner radius and outer radius).

For weighted penalized splines, use `method: :penalized` with a base-10 logarithmic `penalty:`. Logistic fits accept `penalty:`, `step_tolerance:` and `restarts:`. Sphere fits accept `tolerance:` and `max_iterations:`.

`spline_grid_derivatives(x, y, second: true)` returns both derivative arrays at the knots. Inspect piecewise coefficients with `spline_coefficients(model)`. Transform a spline or barycentric interpolant in place with `transform_interpolant!(model, x: [a, b], output: [c, d])` to obtain c f(a x + b) + d. Supply `y:` and `z:` for additional axes.

### Surfaces, volumes and scattered data

```ruby
surface = Alglib.spline_2d([0, 1], [0, 1], [[1, 2], [3, 4]], method: :bilinear)
surface.call(0.5, 0.5) # => 2.5
points = [[0, 0], [1, 0], [0, 1], [1, 1]]
model, report = Alglib.fit_rbf(points, [1, 2, 3, 4])
model.call([0.5, 0.5]) # approximately 2.5
```

Index nodes as `values[y][x]` for `spline_2d(x, y, values)` or `values[z][y][x]` for `spline_3d(x, y, z, values)`. Each node is a scalar or a fixed-size vector. The 2D methods are `:bicubic` and `:bilinear`. A nil node marks missing data and affected cells evaluate to NaN. The 3D model uses trilinear interpolation.

`hermite_surface(x, y, values, dx:, dy:, dxy:)` takes derivative grids of matching shape. `clamped_surface` takes a scalar grid and first derivatives at `left:`, `right:`, `bottom:` or `top:`. Supply `mixed:` corner derivatives for adjacent clamped edges. `spline_derivatives(model, x, y)` returns value, dx, dy, dxx, dxy and dyy. Use `component:` for a vector field.

Resize scalar grids with `resample_grid(values, height:, width:)` or `resample_volume(values, depth:, height:, width:)`.

Scattered fits take one point and one scalar or vector observation per row and return a callable and a report.

- `interpolate_scattered(points, values)` uses Shepard weighting with `power: 2.0`. Other methods are `:modified_shepard` with a radius and `:mstab` with optional radius and layers.
- `fit_rbf(points, values)` accepts `:thin_plate`, `:biharmonic`, `:multiquadric`, `:qnn`, `:hierarchical` or `:multilayer`. The last two require `radius:`. Use `trend: :linear`, `:constant` or `:zero`. For supported kernels, `model.derivatives(point, second: true)` returns values, Jacobian and Hessians in ALGLIB's flat component-first layout.
- Both models support `model.grid(x, y)`. A 3D RBF model accepts a third axis.
- `fit_spline_2d(points, values, grid: [nx, ny])` returns a surface callable as `surface.call(x, y)`. Choose `method: :block`, `:naive` or `:fast` and optional `penalty:`.

Use a flat boolean `mask:` in `grid`, with x changing fastest. Skipped nodes return nil. Hierarchical RBF fits accept `basis: :compact` or `:gaussian`, a `support:` coefficient and `max_iterations:`. RBF models expose `parameters`, `version` and `fast_call(point)`. Surface fitting accepts `area: [xmin, xmax, ymin, ymax]` or `:auto` and `trend:`. IDW fits also accept a constant, `:constant` or `:zero` trend.

`Alglib.load_interpolant(Alglib.dump_interpolant(model))` copies 1D and 2D splines, barycentric, IDW and RBF models. For a search index use `Alglib::KDTree.from_h(tree.to_h)`. Only load trusted snapshots with the original symbol keys and metadata.

## Spatial search

Use `kd_tree(points, tags: ...)` to build an index. Call `nearest(point, count: 3)` or `within_radius(point, radius: 1.0)`. Both return an array of neighbors with `point`, `distance`, and `tag` fields. The default tags are the zero-based indices of the input points.

Set `self_match: false` to exclude exact matches. `nearest` accepts `epsilon:` for approximate search and `within_radius` accepts `sorted: false`. `within_box(minimum, maximum)` includes both endpoints and returns neighbors with `distance` set to nil.

```ruby
tree = Alglib.kd_tree([[0, 0], [3, 4], [8, 2]], tags: [:a, :b, :c])
hit = tree.nearest([3, 3]).first
[hit.tag, hit.distance] # => [:b, 1.0]
tree.within_box([2, 2], [4, 4]).map(&:tag) # => [:b]
```

## Fast transforms

`fft` and `ifft` work with a full complex spectrum.

```ruby
spectrum = Alglib.fft([1.0, 2.0, 3.0, 4.0])
signal = Alglib.ifft(spectrum)
signal.map { |z| z.real.round } # => [1, 2, 3, 4]

# A two-tap moving average with zero padding outside the input.
Alglib.convolve([2, 4, 6], [0.5, 0.5]).map(&:round) # => [1, 3, 5, 3]
```

Use `convolve`, `correlate`, and `hartley_transform` for other one-dimensional operations. Pass `circular: true` for circular convolution or correlation. Correlation lists nonnegative lags before negative lags. Pass `inverse: true` to invert a Hartley transform.

`inverse_real_fft(spectrum)` reconstructs real samples from the full spectrum. `deconvolve(signal, response, circular: false)` inverts real or complex convolution.

## Integration and ordinary differential equations

`integrate(left, right)` integrates the given block over a finite interval.

```ruby
value, report = Alglib.integrate(0.0, Math::PI) { |x| Math.sin(x) }
report.terminationtype # => 1
```

```ruby
solution, report = Alglib.solve_ode([1.0], [0.0, 0.5, 1.0]) do |y, _x|
  [y.first]
end
solution.points # => [0.0, 0.5, 1.0]
solution.values.last.first # approximately Math::E
```

Each row of `solution.values` holds the state at the corresponding point. Grids can be strictly ascending or descending. Set `initial_step:` to choose the starting step length, or leave it at `0.0` for automatic selection.

Integrand and derivative values must remain finite when converted to doubles. A nonfinite callback result raises `ArgumentError`. If the calculation itself produces a nonfinite value, both methods return `[nil, report]` with `terminationtype == -8`.

Use `max_width:` to limit subinterval width or `singularities: [alpha, beta]` for integrable endpoint powers greater than −1. With `distances: true`, the block receives x, x − left, and right − x.

```ruby
rule = Alglib.gauss_quadrature(7, kronrod: true)
rule.integrate { |x| x**2 } # approximately 2/3
```

`gauss_quadrature(order)` supports `family: :legendre`, `:jacobi` (alpha, beta), `:laguerre` (alpha) and `:hermite`. Legendre and Jacobi support odd-order Kronrod rules. Access `nodes`, `weights` and the embedded `gauss_weights`. For custom measures use `quadrature_from_recurrence(order, alpha:, beta:, mass:)` with `:gauss`, `:kronrod`, `:radau` or `:lobatto`. Supply one or two fixed `endpoints:` for Radau and Lobatto respectively.

## Data analysis

`pca(observations)` returns `variances` and `components`. The components are the columns of the returned basis. Pass `components:` to request a leading subset. With sparse input, `components:` is required. The convenience method `pca_build_basis(rows)` exposes the full basis as a hash with keys `"s2"` (variances) and `"v"` (vectors).

```ruby
rows = [[1, 2], [2, 4], [3, 6]]
fit = Alglib.pca(rows)
fit.variances.map { |v| v.round(6) } # => [5.0, 0.0]
axis = fit.components.transpose.first
# Center observations before projecting them onto the first component.
scores = Alglib.multiply([[-1, -2], [0, 0], [1, 2]], axis)
scores.map { |v| v.abs.round(3) } # => [2.236, 0.0, 2.236]
```

The sign of each principal axis is arbitrary. Compare explained variances or absolute scores across implementations.

`k_means(points, clusters: 2, seed: 42)` and `hierarchical_clustering(points, clusters: 2)` return one cluster index per point in `assignments`. The hierarchical result's `dendrogram_nodes` maps those flat cluster indices to nodes in the native report.

`fit_linear_regression`, `fit_logistic_regression`, `fit_random_forest`, and `fit_neural_network` return a predictor and its report. Select `task: :classification` for a forest or neural-network classifier. A regressor's `predict` returns a fitted value. A classifier's `predict` returns the original Ruby class label and `call` returns probabilities in `classes` order.

```ruby
model, report = Alglib.fit_logistic_regression(
  [[-3], [-2], [-1], [1], [2], [3]],
  [:low, :low, :low, :high, :high, :high]
)
model.predict([2]) # => :high
```

`distance_matrix(points, distance: :euclidean)` and `hierarchical_clustering` accept Euclidean, Manhattan, Chebyshev, cosine, Pearson and Spearman distances. Use `distance: :precomputed` for a square distance matrix. Cut a hierarchy with exactly one of `clusters:`, `threshold:` (distance) or `correlation:`.

`fit_knn(features, targets, neighbors: 5)` follows the same predictor interface. Choose `task: :classification` for class labels. `predict_many(rows)` returns one prediction per row. `errors(features, targets)` returns RMS, mean absolute and mean relative errors, plus classification error and cross entropy for classifiers. `Alglib::Predictor.from_h(model.to_h)` restores a trusted model with its class labels.

`fit_linear_regression` accepts observation standard deviations as `deviations:`. Build predictors from coefficients with `linear_model([slope, intercept])` or `logistic_model(rows, classes: labels)`. Each logistic row ends with the intercept and the last class is the reference.

Random forests support `subsample:`, `variables:` per split and `importance:` (`:none`, `:gini`, `:oob_gini`, `:permutation`). Neural networks support `decay:` and `ensemble:` size. Single networks expose `loss_derivatives(features, targets, hessian: false, loss: :squared)` for loss, gradient and optional Hessian. `cross_validate(features, targets, folds: 5)` returns validation and training reports.

`fisher_discriminant(features, labels)` returns a direction or a basis with `full: true`. `decision_split(values, labels)` returns the threshold, classes, side probabilities and entropy for binary labels, or nil when no split exists.

Use `model.with_neighbors(3, epsilon: 0.01)` to change KNN settings on a copy. Forests accept a variable count or fraction and `split: :random`, `:midpoint` or `:best`. A forest's `compress!` mutates it and returns the compression ratio. `decision_split_errors(values, labels)` returns the threshold, RMS and cross-validation RMS plus sorted observations and labels.

Neural regression accepts `output_bounds: [lower, upper]` with one optionally open end. Training methods include `:lm`, `:lbfgs` and `:early_stopping`. For a single early-stopped model, supply `validation: [features, targets]`. Bagging with LM or L-BFGS returns a third out-of-bag report. The default trainer accepts sparse features. Single networks support sparse evaluation of `errors`, squared `loss` and its gradient.

```ruby
model, report = Alglib.fit_neural_network([[0], [1], [2]], [1, 3, 5], hidden: [])
model.layers # => [1, 1]
snapshot = model.parameters
copy = model.with_parameters(**snapshot)
```

Networks expose `classifier?`, `weight_count` and `cross_validate(..., method: :lbfgs)`. `Alglib::NeuralNetwork.activation(0.5, kind: :tanh)` returns the value and two derivatives. Ensembles expose `classifier?` and `dimensions`.

### Time series

`moving_average(values, window: n)` supports `:simple` and `:linear`. `exponential_moving_average(values, alpha: a)` takes a smoothing factor. Both preserve the input.

```ruby
series = Alglib.ssa([2.0] * 16, window: 4, components: 1)
trend, noise = series.decompose
forecast = series.forecast(3)
series.append(2.0)
```

The singular spectrum model also exposes `basis` and `recurrence`. Use `realtime: true` for incremental basis updates. `fit_markov_chain(tracks)` returns a transition matrix and a report. A track contains one state distribution per time step. Transition probabilities are indexed by destination row and source column. Optional `fixed:` and `bounds:` hashes use `[row, column]` keys.

`ssa` accepts a fixed basis matrix in `components:` with one row per window element, plus `memory_limit:` and `power_up:`. Use `last_window` for the most recent trend and noise. Markov fits accept linear `constraints:` over the transition matrix in row-major order.

## Random sampling

`random_normal` and `random_uniform` return one value. Pass a count to return an array. Both accept `seed:`. Keep a generator from `random_generator(seed: 42)` to replay a sequence of `normal` and `uniform` draws.

Where provided, `seed:` accepts a nonnegative integer for reproducibility. Omitting it or passing `nil` uses a random seed.

A generator also offers `normal_pair`, `normal_matrix(rows, columns)`, `unit_circle`, `integer(limit, count)` (exclusive limit), `exponential(count, rate: 1.0)` and `sample(values, count, continuous: false)`. Omit the count for a single draw.

```ruby
sample, report = Alglib.mcmc([0], epochs: 100, walkers: 8, burn_in: 20, seed: 42) do |(x)|
  -0.5 * x**2
end
sample.points.size # => 800
```

The block computes a log density. Supply an initial point or a population. `sample.log_densities` corresponds to the rows of `sample.points`. Options include `thinning:`, a temperature ladder via `temperatures:`, and proposal methods `:gaussian` (optional `covariance:`), `:stretch`, `:walk`, `:goodman_weare`, `:differential_evolution` and `:snooker`.

For adaptive tempering, use `temperatures: { count: 3, maximum: 4, adaptation: [0.05, 1000] }` with the initial rate and decay time. `mcmc_batches` takes the same arguments as `mcmc` and returns an enumerator. Call `take(n)` to run n successive batches with one burn-in. Returning `:stop` from `progress:` ends the stream after the current batch.

## Statistics

With one sample, `t_test` runs a one-sample test. With two independent samples, it defaults to Welch's test and accepts `equal_variance: true` for the pooled test. Read the p-values through `two_sided`, `less`, and `greater`.

The descriptive statistics methods include `sample_moments`, `sample_mean`, `sample_variance`, `sample_skewness`, `sample_kurtosis`, `sample_adev`, `sample_median`, and `sample_percentile`. Use `correlation(x, y, method: :pearson)` or choose `:spearman` for rank correlation. Use `cov2`, `pearson_corr2`, and `spearman_corr2` for pairs of vectors.

`cov_matrix`, `pearson_corr_matrix`, and `spearman_corr_matrix` accept optional row and column counts. The `cov_matrix2`, `pearson_corr_matrix2`, and `spearman_corr_matrix2` methods accept optional row, first-column, and second-column counts. By default, the matrices in a cross-covariance or cross-correlation must have matching row counts. `rank_data` and `rank_data_centered` accept optional row and column counts and return a new matrix.

Other hypothesis tests include `pearson_correlation_significance`, `spearman_rank_correlation_significance`, `jarque_bera_test`, `f_test`, `one_sample_sign_test`, `one_sample_variance_test`, `wilcoxon_signed_rank_test`, `mann_whitney_u_test`, `student_test_1`, `student_test_2`, and `unequal_variance_t_test`.

```ruby
values = [1.0, 2.0, 3.0, 4.0]
mean = Alglib.sample_mean(values)
variance = Alglib.sample_variance(values)
moments = Alglib.sample_moments(values) # => { "mean" => ..., "variance" => ..., ... }

matrix = [[1, 2], [3, 4], [5, 6]]
covariance = Alglib.cov_matrix(matrix)
correlation = Alglib.pearson_corr_matrix(matrix)
ranked = Alglib.rank_data(matrix)
centered = Alglib.rank_data_centered(matrix)

covariance = Alglib.cov_matrix(matrix, 3, 2) # Explicit prefix
result = Alglib.pearson_correlation_significance(0.8, 10) # => { "bothtails" => ..., ... }
```

## Special functions and distributions

| Family | Ruby methods |
| --- | --- |
| Gamma and beta | `gamma_function`, `lngamma`, `beta`, `incomplete_beta`, `inv_incomplete_beta`, `incomplete_gamma`, `incomplete_gamma_c`, `inv_incomplete_gamma_c` |
| Error functions | `error_function`, `error_functionc`, `inv_erf` |
| Normal and bivariate normal | `normal_pdf`, `normal_cdf`, `normal_quantile`, `inv_normal_cdf`, `bivariate_normal_pdf`, `bivariate_normal_cdf` |
| Student's t | `student_t_cdf`, `student_t_quantile`, `student_t_distribution`, `inv_student_t_distribution` |
| F | `f_distribution`, `fc_distribution`, `inv_f_distribution` |
| Chi-square | `chi_square_distribution`, `chi_square_c_distribution`, `inv_chi_square_distribution` |
| Binomial | `binomial_distribution`, `binomial_c_distribution`, `inv_binomial_distribution` |
| Poisson | `poisson_distribution`, `poisson_c_distribution`, `inv_poisson_distribution` |
| Exponential integrals | `exponential_integralei`, `exponential_integralen` |
| Bessel | `bessel_i0`, `bessel_i1`, `bessel_j0`, `bessel_j1`, `bessel_jn`, `bessel_k0`, `bessel_k1`, `bessel_kn`, `bessel_y0`, `bessel_y1`, `bessel_yn` |
| Elliptic | `elliptic_integral_e`, `elliptic_integral_k`, `elliptic_integral_k_high_precision`, `incomplete_elliptic_integral_e`, `incomplete_elliptic_integral_k`, `jacobian_elliptic_functions` |
| Other | `airy`, `psi`, `dawson_integral`, `fresnel_integral`, `sine_cosine_integrals`, `hyperbolic_sine_cosine_integrals`, `normal_distribution`, `inv_normal_distribution` |

`orthogonal_polynomial(family, degree, x)`, `orthogonal_series(family, coefficients, x)` and `orthogonal_coefficients(family, degree)` support `:legendre`, `:laguerre`, `:hermite` and `:chebyshev`. Evaluation also supports `:chebyshev_second`. Use `chebyshev_to_power(coefficients)` for conversion to ascending powers.

### Tails and inverse functions

```ruby
cutoff = Alglib.normal_quantile(0.975)
cutoff.round(3) # => 1.96
Alglib.normal_cdf(-cutoff).round(3) # => 0.025

# Invert the upper tail for a chi-square distribution.
threshold = Alglib.inv_chi_square_distribution(4, 0.05)
Alglib.chi_square_c_distribution(4, threshold).round(3) # => 0.05

# The coefficients describe P₂(x) = −0.5 + 1.5 x².
Alglib.orthogonal_coefficients(:legendre, 2) # => [-0.5, 0.0, 1.5]
```

`inv_f_distribution` also takes an upper-tail probability. `inv_binomial_distribution(k, n, probability)` solves for the per-trial success probability. `inv_poisson_distribution(k, probability)` solves for the mean. Both hold the event count k fixed.

## When to use Raw

Use the [Raw API](raw-api.md) for manual iteration, matrix-free reverse communication, reusable workspaces, in-place block operations, LP test problems and QPX exchange. For an overview of which operations are handled internally, see [high-level coverage](workflow-coverage.md). The [binding table](https://github.com/kojix2/ruby-alglib/blob/main/data/api_bindings.tsv) maps native operations to workflows and their tests. Multiple native operations can participate in a single workflow.

## Updating older calls

- Pass dimensions to the corresponding statistics method. For example, use `cov_matrix(data, rows, columns)` in place of `cov_matrix_with_size`.
- Use `random_normal` and `random_normal(count)` for calls to `hqrnd_normal` and `hqrnd_normalv(count)`. Pass `seed:` for reproducible samples or use `Alglib::Raw.hqrndseed` to control the native seed pair.
- Pass arrays directly to numerical methods such as `Alglib::Raw.fftr1d(values)` in place of the old array converters and native pointer accessors.
