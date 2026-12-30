# Numo and MemoryView

The base gem works with Ruby arrays alone. These optional integrations are available in the source checkout after 0.2.0. Build the extension as described in [Development](development.md#installation) and run the snippets with `ruby -Ilib`.

## Pass a Numo array

Install `numo-narray-alt` and load it in your application. A vector has one dimension. A matrix has two, with observations or equations in rows. You can mix Ruby and Numo arrays in the same call.

```ruby
require 'alglib'
require 'numo/narray/alt'

a = Numo::DFloat[[3, 1], [1, 2]]
x, report = Alglib.solve_linear(a, [9, 8], output: :numo)
raise "Solver stopped with code #{report.terminationtype}" unless x

p x.to_a               # => [2.0, 3.0]
p Alglib.multiply(a, x) # => [9.0, 8.0]
```

High-level methods using the shared vector and matrix validators accept Numo inputs, including dense linear algebra, curve fitting, interpolation, optimization starting points and statistical samples. Pass normal Ruby objects for configuration, callbacks, solver state and mutable Raw buffers. The integration does not change callback arguments.

## Choose the result type

The default `output: :array` keeps the existing Ruby result types. Request `output: :numo` to convert each numeric array in the following results to an independent `Numo::DFloat` or `Numo::DComplex`. Load Numo first. Reports and failed solutions (`nil`) retain their original types.

| Methods | Converted values |
| --- | --- |
| `solve_linear`, `least_squares` | Solution vector or matrix |
| `multiply` | Product vector or matrix |
| `cov_matrix`, `pearson_corr_matrix`, `spearman_corr_matrix` and their `matrix2` variants | Matrix of statistics |
| `moving_average`, `exponential_moving_average` | Smoothed vector |
| `svd`, `pca` | Numeric arrays inside the decomposition or basis |
| `fft`, `ifft`, `inverse_real_fft`, `hartley_transform` | Transformed samples |
| `convolve`, `deconvolve`, `correlate` | Result vector |

## Use a MemoryView

Install `ndav-numo-narray` to let Numo export the Ruby MemoryView protocol. The bridge is optional even when returning Numo results. Other exporters can provide the same protocol directly.

```ruby
require 'alglib'
require 'ndav/numo/narray'

samples = Numo::DFloat[1, 2, 3, 4]
p Alglib.sample_mean(samples) # => 2.5
Fiddle::MemoryView.export(samples) do |view|
  p Alglib.sample_mean(view, 2) # => 1.5
end
```

The reader accepts direct one- or two-dimensional views with native double (`d`) or float (`f`) elements, shape and nonnegative byte strides within the exported buffer. Row-major and transposed layouts are supported. A `Fiddle::MemoryView` must still be live. The reader requests a separate view from its exporter and leaves the caller's view open.

For descriptive statistics such as `sample_mean` and `cov_matrix`, native hypothesis tests, real forward FFT, SVD and dense PCA, the reader copies the input into ALGLIB storage without an intermediate Ruby array. The copy finishes under the GVL and the view is released before computation. Other workflows use Ruby arrays internally for validation and indexing. Numo outputs are converted from the completed Ruby results.

Without a bridge, Numo inputs use `to_a`. Complex, integer, reversed and indexed Numo arrays also use this path. Byte-swapped inputs are converted to host order first. Raw memory exporters with unsupported layouts or formats raise `ArgumentError`.

[Runnable examples](https://github.com/kojix2/ruby-alglib/tree/main/examples/numo) cover solving systems, FFT round trips and PCA.
