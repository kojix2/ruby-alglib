# ruby-alglib

[![test](https://github.com/kojix2/ruby-alglib/actions/workflows/ci.yml/badge.svg)](https://github.com/kojix2/ruby-alglib/actions/workflows/ci.yml)
[![Gem Version](https://badge.fury.io/rb/alglib4.svg)](https://badge.fury.io/rb/alglib4)
[![Lines of Code](https://img.shields.io/endpoint?url=https%3A%2F%2Ftokei.kojix2.net%2Fbadge%2Fgithub%2Fkojix2%2Fruby-alglib%2Flines)](https://tokei.kojix2.net/github/kojix2/ruby-alglib)

- [ALGLIB](https://www.alglib.net/) for Ruby.
- Ruby bindings for the 1,510 functions and types documented in the reference and declared in the public headers of ALGLIB C++ Free Edition 4.08.0.

## Installation

Ruby 3.1 or later and a C++ compiler are required.
On Windows, use [RubyInstaller with Devkit](https://rubyinstaller.org/downloads/).

```sh
gem install alglib4
```

See [Development](docs/development.md#installation) to build from source.

## Ruby API

[Getting started](docs/getting-started.md) walks through solving a system, checking the residual,
fitting measurements and minimizing a function under a bound.

```ruby
require 'alglib'

solution, report = Alglib.solve_linear([[3, 1], [1, 2]], [9, 8])
solution # => [2.0, 3.0]

spline = Alglib.spline([0, 1, 2], [1, 3, 5])
spline.call(1.25) # => 3.5

eigen, report = Alglib.eigen([[2, 1], [1, 2]])
eigen.values # => [1.0, 3.0]

model, report = Alglib.fit_knn([[0], [2], [4]], [:a, :a, :b], task: :classification, neighbors: 1)
model.predict([3.8]) # => :b
```

The [Ruby API](docs/ruby-api.md) covers dense and sparse linear algebra, optimization,
interpolation, fitting, transforms, integration, simulation, statistics and machine learning.
[Numo and MemoryView](docs/numo.md) are optional. Pass Numo vectors and matrices directly and use `output: :numo` on supported methods to obtain Numo results.

Use `Alglib::Raw` for individual native operations, manual iteration, explicit array prefixes and reusable buffers.

## Documentation

- [Ruby API reference](https://kojix2.github.io/ruby-alglib/Alglib.html) and [native bindings reference](https://kojix2.github.io/ruby-alglib/Alglib/Raw.html) on GitHub Pages
- [Ruby API](docs/ruby-api.md) for workflow examples, arguments, and return values
- [Runnable examples](https://github.com/kojix2/ruby-alglib/tree/main/examples) grouped by subject, each with a numerical check
- [Raw API](docs/raw-api.md) for lower-level operations, buffers, and callback contracts
- [High-level API coverage](docs/workflow-coverage.md) for counting rules, classification examples, and the per-function report
- [Development](docs/development.md) for source builds, testing with R, and binding conventions

## License

The ruby-alglib source is MIT licensed. The `alglib4` gem bundles ALGLIB Free Edition and is distributed under GPL 2+. [Licensing details](docs/licensing.md)
