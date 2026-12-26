# Raw interpolation and fitting

See the [Raw API guide](../raw-api.md) for other binding families.

## One-dimensional splines

```ruby
model = Alglib::Raw.spline1dbuildcubic([0, 1, 2], [0, 1, 4])
model.call(1.5) # => 2.25
Alglib::Raw.spline1ddiff(model, 1.5) # => [2.25, 3.0, 2.0]
```

The builders return a `Spline1DInterpolant`. The linear and Hermite buffer variants reuse an instance passed as an output argument. The cubic grid methods return arrays of values or derivatives in the order of the requested points. To transfer a model, use `spline1dserialize` and `spline1dunserialize` with the ALGLIB text format.

The fitting methods return `[model, report]`. The two legacy penalized variants return `[info, model, report]` and retain the original ALGLIB status code.

## Two- and three-dimensional splines

`spline2dbuildbilinearv` and `spline2dbuildbicubicv` build interpolants from x and y axes and a flat values array. Components are adjacent within a node and the x axis varies fastest. The legacy scalar builders take a matrix with one row per y coordinate. The `missing` builders take a Boolean mask with one entry per node and return `NaN` when a query falls in an affected cell. The `vi` methods select a zero-based output component. Use `spline2dserialize` and `spline2dunserialize` for the ALGLIB text format.

`spline2dbuildhermitev` takes first and mixed derivatives at each node. For `spline2dbuildclampedv`, each of the four boundaries takes `[derivative_order, values]` or `nil` for parabolic termination. Left and right boundaries take x derivatives. Bottom and top take y derivatives. Supply mixed derivatives at the bottom-left, bottom-right, top-left, and top-right corners where two clamped edges meet.

For scattered samples with rows of `[x, y, value, ...]`, use `spline2dbuildercreate` and `spline2dbuildersetpoints`, then call `spline2dfit` to get `[model, report]`. The builder methods select the fitting area, grid, prior term, and least-squares solver.

`spline3dbuildtrilinearv` builds a scalar or vector-valued spline from three grid axes and a flat values array. The components are adjacent within each node, with the x axis varying fastest, followed by y and z. `model.call(x, y, z)` returns a number for a scalar spline and an array for a vector-valued spline. `spline3dcalcv` always returns an array.

## Barycentric and polynomial interpolation

```ruby
model = Alglib::Raw.polynomialbuild([0, 1, 2], [1, 4, 9])
model.call(1.5) # => 6.25
Alglib::Raw.polynomialbar2pow(model) # => coefficients for 1 + 2*x + x**2
```

`barycentricbuildfloaterhormann` builds a rational interpolant with the specified order. The coefficient conversion methods support the power and Chebyshev bases. Weighted fits accept optional value or derivative constraints and return `[model, report]`.

## Parametric curves

The `pspline2build` and `pspline3build` families construct curves in two or three dimensions from ordered coordinate rows. Evaluate the curve with `model.call(t)`, or use the matching `diff` and `diff2` methods for `[point, first_derivative]` and `[point, first_derivative, second_derivative]`. The `parametervalues` methods return each knot's parameter, and `arclength` integrates over a parameter interval.

`parametricrdpfixed` simplifies an ordered curve and returns `[points, original_indices, sections]`. Its optional limits are the maximum number of sections and the error tolerance. The `lstfitpiecewiselinearrdp` and `lstfitpiecewiselinearrdpfixed` variants simplify a graph and return `[x, y, sections]`.

## Linear least squares and logistic curve fitting

`lsfitlinear` and its weighted or constrained variants take the observations and a design matrix and return `[coefficients, report]`. Each design row contains the basis functions evaluated at one observation. Constraint rows contain the coefficient multipliers followed by their required dot product.

For nonlinear least squares, create a fitter with `lsfitcreatef` to use finite differences or `lsfitcreatefg` to supply an analytic gradient. The `wf` and `wfg` variants accept observation weights. Pass a callable to `lsfitfit` that receives `[parameters, argument_row]` as two arguments. The analytic gradient callable receives the same arguments and returns `[value, gradient]`. Read `[coefficients, report]` with `lsfitresults`.

`logisticfit4` and `logisticfit5` fit four- and five-parameter logistic curves and return `[coefficients, report]`. Pass the fitted coefficients to `logisticcalc4` or `logisticcalc5` for evaluation. The `ec` and `45x` fitting methods accept optional constraints on the left and right asymptotes. Pass `nil` for an unconstrained asymptote.

## Sphere fitting

Pass one point per row to `fitspherels`, `fitspheremc`, or `fitspheremi` to fit a least-squares, circumscribed, or inscribed sphere. Each returns `[center, radius]`. The minimum-zone method `fitspheremz` returns `[center, inner_radius, outer_radius]`. `fitspherex` exposes the choice of method and the optimizer settings.

## Inverse-distance weighting

Use `idwbuildercreate(nx, ny)` and `idwbuildersetpoints` with one training point per row. Each row contains `nx` coordinates followed by `ny` observed values. `idwfit` returns `[model, report]`. The default MSTAB search radius is the diagonal of the dataset's bounding box, or `1.0` when the points coincide. Set a custom radius with `idwbuildersetalgomstab`. Evaluate with `model.call(point)` or use `idwgridcalc2v` for two-dimensional input. The `subset` variant takes one Boolean per grid point. `idwcreatecalcbuffer` creates a reusable evaluation buffer associated with its model. During an MSTAB fit, another Ruby thread can read the builder's progress with `idwpeekprogress`.

## Radial basis functions

Create an RBF model with `rbfcreate(nx, ny)` and pass training rows containing `nx` coordinates and `ny` values to `rbfsetpoints`. Choose a construction algorithm if needed, then call `rbfbuildmodel` and check the returned report's `terminationtype`. Evaluate with `model.call(point)` and use `rbfserialize` or `rbfunserialize` for the ALGLIB text format. During a hierarchical build, another Ruby thread can read `rbfpeekprogress` and call `rbfrequesttermination`.

`rbfdiff` returns `[values, jacobian]`. `rbfhess` adds a third array for the Hessians. Derivative entries follow ALGLIB's flat, component-first layout. Buffered evaluation methods write to the arrays you pass in. Recreate a calculation buffer after fitting a replacement model. The `rbfgridcalc2v` and `rbfgridcalc3v` methods return grid values with adjacent output components and the x axis varying fastest. The `subset` variants take one Boolean per grid point.
