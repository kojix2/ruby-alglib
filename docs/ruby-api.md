# Ruby API

Load the library with `require 'alglib'`. The `Alglib` methods assemble common numerical workflows. Pass vectors as arrays and dense matrices as rectangular arrays of rows. Methods that take a complete vector or matrix validate its dimensions.

Real-valued inputs accept `Integer`, `Float`, `Rational`, and `BigDecimal`. Load the `bigdecimal` gem to construct `BigDecimal` values. A custom real `Numeric` value can provide `to_f`. Dense linear solves, FFTs, convolution, and correlation also accept `Complex` with supported real components. Integer parameters such as dimensions, iteration counts, and seeds require `Integer`.

ALGLIB computes in native double precision. Real floating-point results are `Float`, and complex results have `Float` components. Nonfinite values generally raise `ArgumentError`. Methods with open bounds can take explicit infinities. `normal_quantile` and `student_t_quantile` return infinities at probabilities `0` and `1` and raise `FloatDomainError` if a positive tail probability rounds to zero.

Transforms, spline evaluation, prediction, spatial search, and t-tests raise `FloatDomainError` if they produce nonfinite results from finite inputs.

Solvers with reports return `[result, report]`. When no usable result is available, they return `[nil, report]`. Malformed inputs raise Ruby exceptions. Reports retain solver-specific diagnostics.

Numerical overflow is reported with `terminationtype == -8` where the solver exposes a termination code. SVD and the fitted model reports for linear regression, random forests, neural networks, and scattered interpolation expose `success?`. PCA raises `FloatDomainError` if its variances or basis contain a nonfinite value.

Use [Alglib::Raw](raw-api.md) to choose individual ALGLIB operations, work with explicit array prefixes, or manage solver state and buffers. You can pass the sparse matrix from `Alglib.sparse_matrix` or the interpolant from `Alglib.spline` directly to matching `Raw` operations.

For GVL behavior, progress, cancellation, and Ractor restrictions, see [Threads and Ractors](concurrency.md).

## Linear algebra

`solve_linear(matrix, rhs)` accepts real or complex dense systems with vector or matrix right-hand sides. Multiple right-hand sides and solutions are stored in columns. `sparse_matrix(matrix)` builds a sparse matrix that `solve_linear` accepts with a real vector.

`least_squares(matrix, rhs, threshold: 0.0)` handles real rectangular systems with one right-hand side and can return a minimum-norm solution for rank-deficient systems. `svd(matrix, vectors: :economy)` returns a decomposition with `u`, `singular_values`, and `vt`, plus a report with `success?`. Choose `vectors: :none` for singular values only or `vectors: :full` for full bases.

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

## Root finding

`polynomial_roots(coefficients)` takes coefficients in ascending degree order. For example, `polynomial_roots([-6, 2])` finds the root of `2x - 6`.

`solve_nonlinear(initial, jacobian: ...)` takes a block returning one residual per equation. The Jacobian has equations in rows and variables in columns. Use `equations:` when the number of equations differs from the number of variables.

## Interpolation and curve fitting

`spline(x, y, method: :cubic)` builds a callable natural cubic spline from x coordinates that remain distinct at the solver's working precision. Use `:linear` or `:monotone` to select those methods. `interpolate_scattered(points, values, power: 2.0)` returns a callable scalar inverse-distance interpolant and a fit report.

`fit_nonlinear_least_squares(features, targets, initial: ...)` takes a model block receiving the parameters and one feature row. Pass `gradient:` for analytic derivatives or `diff_step:` to choose the finite-difference step. Use `step_tolerance:` and `max_iterations:` to set stopping conditions. The result holds the fitted parameters.

## Spatial search

Use `kd_tree(points, tags: ...)` to build an index. Call `nearest(point, count: 3)` or `within_radius(point, radius: 1.0)`. Both return an array of neighbors with `point`, `distance`, and `tag` fields. The default tags are the zero-based indices of the input points.

## Fast transforms

`fft` and `ifft` work with a full complex spectrum.

```ruby
spectrum = Alglib.fft([1.0, 2.0, 3.0, 4.0])
signal = Alglib.ifft(spectrum)
```

Use `convolve`, `correlate`, and `hartley_transform` for other one-dimensional operations. Pass `circular: true` for circular convolution or correlation. Correlation lists nonnegative lags before negative lags. Pass `inverse: true` to invert a Hartley transform.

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

## Data analysis

`pca(observations)` returns `variances` and `components`. The components are the columns of the returned basis. Pass `components:` to request a leading subset. With sparse input, `components:` is required.

`k_means(points, clusters: 2, seed: 42)` and `hierarchical_clustering(points, clusters: 2)` return one cluster index per point in `assignments`. The hierarchical result's `dendrogram_nodes` maps those flat cluster indices to nodes in the native report.

`fit_linear_regression`, `fit_logistic_regression`, `fit_random_forest`, and `fit_neural_network` return a predictor and its report. Select `task: :classification` for a forest or neural-network classifier. A regressor's `predict` returns a fitted value. A classifier's `predict` returns the original Ruby class label and `call` returns probabilities in `classes` order.

```ruby
model, report = Alglib.fit_logistic_regression(
  [[-3], [-2], [-1], [1], [2], [3]],
  [:low, :low, :low, :high, :high, :high]
)
model.predict([2]) # => :high
```

## Random sampling

`random_normal` and `random_uniform` return one value. Pass a count to return an array. Both accept `seed:`. Keep a generator from `random_generator(seed: 42)` to replay a sequence of `normal` and `uniform` draws.

Where provided, `seed:` accepts a nonnegative integer for reproducibility. Omitting it or passing `nil` uses a random seed.

## Statistics

With one sample, `t_test` runs a one-sample test. With two independent samples, it defaults to Welch's test and accepts `equal_variance: true` for the pooled test. Read the p-values through `two_sided`, `less`, and `greater`.

The descriptive statistics methods include `sample_moments`, `sample_mean`, `sample_variance`, `sample_skewness`, `sample_kurtosis`, `sample_adev`, `sample_median`, and `sample_percentile`. Use `cov2`, `pearson_corr2`, and `spearman_corr2` for pairs of vectors.

`cov_matrix`, `pearson_corr_matrix`, and `spearman_corr_matrix` accept optional row and column counts. The `cov_matrix2`, `pearson_corr_matrix2`, and `spearman_corr_matrix2` methods accept optional row, first-column, and second-column counts. By default, the matrices in a cross-covariance or cross-correlation must have matching row counts. `rank_data` and `rank_data_centered` accept optional row and column counts and return a new matrix.

Other hypothesis tests include `pearson_correlation_significance`, `spearman_rank_correlation_significance`, `jarque_bera_test`, `f_test`, `one_sample_variance_test`, `wilcoxon_signed_rank_test`, `mann_whitney_u_test`, `student_test_1`, `student_test_2`, and `unequal_variance_t_test`.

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

## Updating older calls

- Pass dimensions to the corresponding statistics method. For example, use `cov_matrix(data, rows, columns)` in place of `cov_matrix_with_size`.
- Use `random_normal` and `random_normal(count)` for calls to `hqrnd_normal` and `hqrnd_normalv(count)`. Pass `seed:` for reproducible samples or use `Alglib::Raw.hqrndseed` to control the native seed pair.
- Pass arrays directly to numerical methods such as `Alglib::Raw.fftr1d(values)` in place of the old array converters and native pointer accessors.
