# Development

## Installation

Ruby 3.1 or later and a C++ compiler are required.

Clone the repository and build the extension.

```sh
git clone https://github.com/kojix2/ruby-alglib
cd ruby-alglib
bundle install
rake ext:alglib # Extract the pinned Free Edition into vendor/alglib/4.08.0.
rake compile
rake install
```

Windows is unsupported.

## Binding conventions

Put each native API family under `ext/alglib/bindings/<domain>/` and group families with several files in a subdirectory, such as `data_analysis/neural_network/`. Use the solver or model name to distinguish families with similar operations, as in `bleic.cpp` and `qpx_problem.cpp`. A binding file owns its implementation, associated Ruby types, and registration. Shared implementation stays with the family that owns it. Put domain-independent utilities in `bindings/support/`.

`bindings/extension.cpp` registers binding families by domain. Register a type before bindings that depend on it. Use distinct C++ basenames because mkmf emits one object per basename. The extracted upstream tree lives in `vendor/alglib/<version>/`.

Add upstream operations to `Alglib::Raw`. The binding manages conversion between Ruby arrays and ALGLIB containers, checks native input requirements, and exposes solver state, buffers, and diagnostics. Document mutation, output shape, and callback contracts against the bundled ALGLIB reference.

Ruby workflows live under `lib/alglib/` and compose `Raw` operations. They choose defaults, validate complete inputs, adapt callbacks and labels, and shape results for callers. Keep helpers with the code that owns them. For example, `arguments.rb` handles shared input checks and `optimization/bounds.rb` translates Ruby's open bounds into the representation used by the solvers. Convenience names that directly forward arguments and results live in `raw_aliases.rb`.

Group tests by API family and record their paths in `data/api_bindings.tsv`. Test the Ruby workflow and the underlying binding together when they exercise the same numerical operation.

Release the GVL only around native computation with private data or synchronized state. Copy Ruby inputs and construct Ruby outputs with the GVL held. Numeric conversion can invoke Ruby code, so check state ownership and buffer compatibility after conversion. Use the shared `without_gvl` helper to propagate native exceptions back through Rice. See [Threads and Ractors](concurrency.md) and the [CRuby thread C API](https://docs.ruby-lang.org/capi/en/master/d6/dfb/include_2ruby_2thread_8h.html).

After fetching ALGLIB, run `bundle exec rake api:coverage` to print the reference anchors, public declarations, Ruby entry points, and associated tests as TSV. The 1,510 entries that appear in both upstream sources have recorded Ruby bindings. The 62 entries labeled `scope-review` are header-only declarations such as C++ array wrappers and runtime utilities. Run `bundle exec rake api:check` after compiling to check for missing documented APIs and verify the recorded entry points against the loaded extension.

## C++ bindings with Rice

The extension uses [Rice](https://github.com/ruby-rice/rice).

## Testing

Run `bundle exec rake test api:check` after compiling. The tests are grouped by API family. Install R with `Rscript` on the path and install the R packages `jsonlite`, `e1071`, and `DescTools` to run the suite.

Use `RReference.evaluate(code, **inputs)` to compare results with independent R implementations. Pass Ruby vectors and rectangular matrices as inputs. Return a named R list to check several results in a single process. The test helper preserves matrix rows and columns, complex values, and nonfinite numbers. It maps R's missing values to Ruby `nil` and length-one R vectors to Ruby scalars. Existing checks for expected values, numerical invariants, and Ruby API behavior can accompany the R comparison.

## Ruby Gem Release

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

## Call for committers and owners

This project is looking for a committer and an owner. The original developer, kojix2, is not familiar with the C++ programming language or mathematical calculations. If there is a suitable owner, kojix2 will gladly transfer this project (provided that kojix2 can maintain commit rights).
