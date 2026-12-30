# Ruby examples

Each script runs independently and checks a numerical result. Run one with an installed `alglib4` gem or use the extension from a [source build](../docs/development.md#installation).

```sh
# From the installed gem
ruby "$(gem contents alglib4 --show-install-dir)/examples/linear_algebra/repeated_solves.rb"

# From a checkout
ruby examples/linear_algebra/repeated_solves.rb
bundle exec ruby -Ilib examples/linear_algebra/repeated_solves.rb
```

Run the examples that need only alglib4 from a compiled checkout with `bundle exec rake examples`. See the [Ruby API guide](../docs/ruby-api.md) for argument conventions and additional methods.

| Subject | Examples |
| --- | --- |
| Linear algebra | [Reuse an LU factorization](linear_algebra/repeated_solves.rb) · [Steady temperatures with a sparse matrix](linear_algebra/sparse_heat.rb) · [Extract the strongest singular component](linear_algebra/principal_direction.rb) |
| Optimization | [Check an analytic gradient with OptGuard](optimization/gradient_check.rb) · [Allocate resources with linear constraints](optimization/resource_allocation.rb) · [Optimize without derivatives](optimization/box_bounds.rb) |
| Root finding | [Find real and complex polynomial roots](root_finding/polynomial.rb) · [Intersect a circle and a line](root_finding/intersection.rb) |
| Curve fitting | [Estimate exponential decay](curve_fitting/decay.rb) · [Estimate a quadratic trend](curve_fitting/quadratic.rb) |
| Interpolation | [Use values and slopes at knots](interpolation/hermite.rb) · [Interpolate a rectangular grid](interpolation/surface.rb) · [Reconstruct a surface from scattered points](interpolation/scattered.rb) |
| Spatial search | [Find the closest station](spatial_search/nearest_station.rb) · [Find points in a box or radius](spatial_search/region.rb) |
| Fast transforms | [Identify a tone in a real signal](fast_transforms/frequency.rb) · [Locate a pulse by cross-correlation](fast_transforms/matched_filter.rb) |
| Integration | [Integrate a function with an endpoint singularity](integration/adaptive.rb) · [Reuse a Gaussian quadrature rule](integration/quadrature.rb) |
| Differential equations | [Follow a cooling object over time](differential_equations/cooling.rb) · [Integrate coupled equations of motion](differential_equations/oscillator.rb) |
| Data analysis | [Predict labels and probabilities](data_analysis/classification.rb) · [Group points with k-means](data_analysis/clusters.rb) · [Project data onto a principal axis](data_analysis/pca.rb) |
| Time series | [Smooth a short series](time_series/smoothing.rb) · [Forecast a periodic sequence](time_series/forecast.rb) |
| Random | [Estimate uncertainty by resampling](random/resampling.rb) · [Continue sampling after burn-in](random/markov_chain.rb) |
| Statistics | [Summarize observations and rank association](statistics/sample_summary.rb) · [Compare two independent samples](statistics/welch.rb) |
| Special functions | [Compute a normal cutoff and tail probability](special_functions/normal_tail.rb) · [Convert a Chebyshev series to powers](special_functions/polynomial_basis.rb) |

## Optional Numo examples

With `numo-narray-alt`, [solve multiple systems](numo/solve.rb) or [transform a signal](numo/spectrum.rb). Install `ndav-numo-narray` as well to [analyze a transposed MemoryView](numo/memory_view.rb).

```sh
gem install numo-narray-alt ndav-numo-narray
ruby -Ilib examples/numo/solve.rb
ruby -Ilib examples/numo/spectrum.rb
ruby -Ilib examples/numo/memory_view.rb
```

See [Numo and MemoryView](../docs/numo.md) for supported inputs, output types and copying behavior.
