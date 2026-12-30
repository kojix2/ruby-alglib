# Getting started with the Ruby API

Install the `alglib4` gem and load it with `require 'alglib'`. Each example below runs on its own. The [Ruby API guide](ruby-api.md) lists the methods and options by subject.

## Solve a system and check the result

For the equations 3x + y = 9 and x + 2y = 8, each matrix row holds the coefficients of one equation. The vector on the right uses the same row order.

```ruby
require 'alglib'

a = [[3, 1], [1, 2]]
b = [9, 8]
point, report = Alglib.solve_linear(a, b)
raise "Solver stopped with code #{report.terminationtype}" unless point

p point # => [2.0, 3.0]
residual = Alglib.multiply(a, point).zip(b).map { |actual, target| actual - target }
p residual.map(&:abs).max < 1e-10 # => true
```

Many solvers return a pair. Destructure it into the numerical result and its report. A nil result tells you that the solver could not produce a usable answer. For example, the second equation below repeats the first, so the system has no unique solution.

```ruby
require 'alglib'

point, report = Alglib.solve_linear([[1, 2], [2, 4]], [3, 6])
p point                  # => nil
p report.terminationtype # => -3
```

Use `least_squares` if a minimum-norm solution is appropriate. For many solves with the same square matrix, compute `factor = Alglib.lu(a)` once and call `factor.solve(b)` for each new vector.

## Fit measurements and predict a new value

Suppose a sensor gives a reading for each known input. Each training row contains the features for one observation. Even a single feature needs a one-element row. Keep the readings in a separate vector.

```ruby
require 'alglib'

inputs = [[0], [1], [2], [3]]
readings = [0.2, 2.1, 4.2, 6.1]
model, report = Alglib.fit_linear_regression(inputs, readings)
raise 'Linear fit failed' unless model && report.success?

p model.coefficients.map { |c| c.round(2) } # => [1.98, 0.18]
p model.predict([4]).round(2)              # => 8.1
p model.predict_many([[4], [5]]).map { |y| y.round(2) } # => [8.1, 10.08]
```

The last coefficient is the intercept. To evaluate a fit on fresh measurements, pass their feature rows and observed values to `model.errors(rows, targets)` and read `rms` or `mean_absolute`. For interpolation through every measured point, use `Alglib.spline` with two flat vectors instead.

## Minimize a function under a bound

The unconstrained minimum of (x − 3)² occurs at 3. Adding the bound x ≤ 2 moves the best feasible point to 2.

```ruby
require 'alglib'

point, report = Alglib.minimize_bounded([0], upper: [2]) do |point|
  x = point.first
  [(x - 3)**2, [2 * (x - 3)]]
end
raise "Solver stopped with code #{report.terminationtype}" unless point
p point.first.round(6) # => 2.0
```

The block receives a vector and returns a value and a gradient vector. If you only have the function value, set `diff_step: 1e-5` and return the scalar. For a system of equations, [root finding](ruby-api.md#root-finding) takes a residual vector and a Jacobian.

## Choose a starting point

| Task | First call | What to read |
| --- | --- | --- |
| Solve a rectangular system | `Alglib.least_squares(a, b)` | Solution and report |
| Estimate a curve between knots | `Alglib.spline(x, y)` | `curve.call(x_new)` |
| Find nearby samples | `Alglib.kd_tree(points)` | `tree.nearest(query).first.distance` |
| Find dominant frequencies | `Alglib.fft(samples)` | Magnitudes via `spectrum.map(&:abs)` |
| Integrate a function | `Alglib.integrate(0, 1) { _1**2 }` | Integral and report |
| Compare independent samples | `Alglib.t_test(x, y)` | `two_sided`, `less`, `greater` |
| Reduce dimensions | `Alglib.pca(rows)` | `variances` and columns of `components` |
| Reproduce a stream of draws | `Alglib.random_generator(seed: 42)` | Repeated calls to `normal` or `uniform` |
