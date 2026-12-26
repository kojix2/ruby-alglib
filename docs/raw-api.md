# Raw API

`Alglib::Raw` exposes ALGLIB operations under their upstream names. Use it for explicit dimensions, solver state, reusable buffers, and algorithm controls. The Ruby bindings document any changes to the C++ input or output arguments. See the [Ruby API guide](ruby-api.md) for complete workflows.

- [Linear algebra](raw/linear-algebra.md) covers dense and sparse matrices, factorizations, and solvers.
- [Interpolation and fitting](raw/interpolation-and-fitting.md) covers splines, curve fitting, and scattered data.
- [Data analysis](raw/data-analysis.md) covers spatial search, clustering, PCA, regression, and sampling.

## Fourier transforms

`fftr1d` returns the full spectrum as an array of `Complex` values. `fftr1dinv(spectrum, n)` accepts the first `n / 2 + 1` frequencies when `n` is supplied. `fftc1d` and `fftc1dinv` update the given array in place, respecting an optional transform length.

## L-BFGS and reverse communication

For a stateful L-BFGS solve, use `Alglib::Raw.minlbfgscreate(memory, initial)`, `minlbfgssetcond`, `minlbfgsoptimize(state, objective)`, and `minlbfgsresults(state)`. For numerical differentiation, create the state with `minlbfgscreatef` and return a scalar from the objective. The report exposes `terminationtype`, `iterationscount`, and `nfev`.

At the lower level, `minlbfgsiteration` yields `[:value, point]`, `[:gradient, point]`, or `[:progress, point, value]`. Reply with a scalar value, `[value, gradient]`, or `nil`, respectively. An iteration returning `nil` means the solve is complete. Solvers that batch vector evaluations, such as `minlm` and `minnlc`, yield `[:values, points, parameters]` or a Jacobian request with the same layout. Reply with one evaluation result per point, in order. The parameters slot is `nil` when the request has no parameters.

## Convolution, correlation, and Hartley transforms

Call `Alglib::Raw.convr1d(signal, response)` for real linear convolution, or `convc1d` for complex data. The circular variants return one period of the signal. The inverse convolution methods expect the convolved signal followed by its response. Correlation takes the signal before the pattern and returns nonnegative lags followed by negative lags. The two input lengths default to the respective array sizes.

The `buf` variants write into a reusable `Alglib::Raw::RealTransformBuffer` or `ComplexTransformBuffer` passed after the input arrays. Use `to_a` to read the current result and `capacity` to inspect the retained native storage length.

```ruby
buffer = Alglib::Raw::RealTransformBuffer.new
Alglib::Raw.convr1dbuf([1, 2, 3], [1, -1], buffer)
buffer.to_a # => [1.0, 1.0, 1.0, -3.0]
```

`fhtr1d` and `fhtr1dinv` update their input arrays in place, respecting an optional transform length.

## Numerical integration

For endpoint singularities, create a state with `Alglib::Raw.autogksingular(a, b, alpha, beta)` and pass it to `autogkintegrate`. The callable receives `x`, `x - a`, and `b - x`. The two distances come from ALGLIB and retain precision near the endpoints. `autogksmoothw(a, b, max_width)` limits the width of each integration interval.

For stepwise evaluation, `autogkiteration(state)` returns the first request as an array of those same three arguments. Call `autogkiteration(state, value)` with each answer until it returns `nil`. A callback exception leaves its request pending, so the same state can resume with `autogkintegrate`.

An integrand reply must convert to a finite double. A nonfinite reply raises `ArgumentError` and leaves the request pending. If the solver itself encounters a nonfinite estimate or result, `autogkresults` returns `[nil, report]` with `terminationtype == -8`.

The Gauss quadrature generators return `[info, nodes, weights]`. The Gauss–Kronrod generators return `[info, nodes, kronrod_weights, gauss_weights]`. The tabulated Legendre rule returns `[nodes, kronrod_weights, gauss_weights, epsilon]`.

## Ordinary differential equations

For stepwise evaluation, create a state with `Alglib::Raw.odesolverrkck` and pass each derivative array back to `odesolveriteration`. `odesolverresults` returns `[points, values, report]`. The report exposes `terminationtype` and `nfev`.

A derivative reply must contain one finite double per state variable. A nonfinite reply raises `ArgumentError` and leaves the request pending. A nonfinite stage or result during the calculation ends the solve with `terminationtype == -8` and empty point and value arrays.

## Root finding

`polynomialsolve` takes coefficients in ascending degree order and returns `[roots, report]`. The report exposes `terminationtype` and `maxerr`. Numerical overflow returns `[nil, report]` with code `-8`. A maximum residual that cannot be computed is `nil`.

Create an LM state with `nleqcreatelm(equations, initial)`. Pass two callables to `nleqsolve`. The merit callback returns the sum of squared residuals and the Jacobian callback returns `[residuals, jacobian]`. Retrieve `[solution, report]` with `nleqresults` or supply a reusable output array to `nleqresultsbuf`.

The merit callback can also return the residual vector. The binding computes its squared norm and records code `-8` if that computation overflows.

`nleqiteration` also accepts replies directly. It returns `[:merit, x]`, `[:jacobian, x]`, `[:progress, x, merit]`, or `nil` when finished. Advance a progress notification without a reply. Restart the state at a new point with `nleqrestartfrom`.
