# Development

## Installation

Ruby 3.1 or later and a C++ compiler are required.

Clone the repository and build the extension.

```sh
git clone https://github.com/kojix2/ruby-alglib
cd ruby-alglib
bundle install
bundle exec rake ext:alglib # Extract the pinned Free Edition into vendor/alglib/4.08.0.
bundle exec rake compile
bundle exec rake install
```

On Windows, use [RubyInstaller with Devkit](https://rubyinstaller.org/downloads/)
for the C++ compiler and Make. CI tests Ruby 3.4, 4.0, and 4.1 on Windows.

## Binding conventions

Put each native API family under `ext/alglib/bindings/<domain>/` and group families with several files in a subdirectory, such as `data_analysis/neural_network/`. Use the solver or model name to distinguish families with similar operations, as in `bleic.cpp` and `qpx_problem.cpp`. A binding file owns its implementation, associated Ruby types, and registration. Shared implementation stays with the family that owns it. Put domain-independent utilities in `bindings/support/`.

`bindings/extension.cpp` registers binding families by domain. Register a type before bindings that depend on it. Use distinct C++ basenames because mkmf emits one object per basename. The extracted upstream tree lives in `vendor/alglib/<version>/`.

Add upstream operations to `Alglib::Raw`. The binding manages conversion between Ruby arrays and ALGLIB containers, checks native input requirements, and exposes solver state, buffers, and diagnostics. Document mutation, output shape, and callback contracts against the bundled ALGLIB reference.

Ruby workflows live under `lib/alglib/` and compose `Raw` operations. They choose defaults, validate complete inputs, adapt callbacks and labels, and shape results for callers. Keep helpers with the code that owns them. For example, `arguments.rb` handles shared input checks and `optimization/bounds.rb` translates Ruby's open bounds into the representation used by the solvers. Convenience names that directly forward arguments and results live in `raw_aliases.rb`.

Group tests by API family and record their paths in `data/api_bindings.tsv`. Record module methods as `Alglib.method` and instance methods as `Alglib::Class#method` beside the corresponding native entry points. A workflow can use several native functions. `rake api:check` checks the recorded methods and flags any public module methods missing from the table. Test the Ruby workflow and the underlying binding together when they exercise the same numerical operation.

Release the GVL only around native computation with private data or synchronized state. Copy Ruby inputs and construct Ruby outputs with the GVL held. Numeric conversion can invoke Ruby code, so check state ownership and buffer compatibility after conversion. Use the shared `without_gvl` helper to propagate native exceptions back through Rice. See [Threads and Ractors](concurrency.md) and the [CRuby thread C API](https://docs.ruby-lang.org/capi/en/master/d6/dfb/include_2ruby_2thread_8h.html).

After fetching ALGLIB, run `bundle exec rake api:coverage` to print the reference anchors, public declarations, Ruby entry points, and associated tests as TSV. The 1,510 entries that appear in both upstream sources have recorded Ruby bindings. The 62 entries labeled `scope-review` are header-only declarations such as C++ array wrappers and runtime utilities. Run `bundle exec rake api:check` after compiling to check for missing documented APIs and verify the recorded entry points against the loaded extension.

### High-level coverage by native function

```sh
bundle exec rake api:workflows
DETAILS=1 bundle exec rake api:workflows > workflow-coverage.tsv
```

Each documented public function name contributes once, even if it has multiple overloads, Ruby methods or tests. Types and header-only candidates are outside the count. This is an inventory of workflow support. It does not measure execution coverage or guarantee every native option is exposed.

| Status | Meaning |
| --- | --- |
| `mapped` | A high-level entry point is recorded alongside the Raw method in `data/api_bindings.tsv`. |
| `internal` | A workflow performs the operation internally or provides the equivalent result, sometimes by composing Ruby operations. |
| `unnecessary` | The high-level interface removes the need for a separate operation, such as managing a reusable buffer. |
| `excluded` | An interface such as reverse communication or native problem interchange would need a substantially different API. |
| `uncovered` | No mapping or reviewed classification exists. New Raw-only names start here. |

The numerator is mapped + internal + unnecessary. The denominator is all functions except excluded. The detailed TSV lists the Ruby entry points or rationale for each function. Review classifications in `data/workflow_coverage.tsv` by name. When adding a direct mapping, remove its prior classification. `api:check` rejects stale names, duplicates, conflicts and blank reasons.

## C++ bindings with Rice

The extension uses [Rice](https://github.com/ruby-rice/rice).

## Testing

Run `bundle exec rake test api:check` after compiling. The tests are grouped by API family. Install R with `Rscript` on the path and install the R packages `jsonlite`, `e1071`, and `DescTools` to run the suite.

Use `RReference.evaluate(code, **inputs)` to compare results with independent R implementations. Pass Ruby vectors and rectangular matrices as inputs. Return a named R list to check several results in a single process. The test helper preserves matrix rows and columns, complex values, and nonfinite numbers. It maps R's missing values to Ruby `nil` and length-one R vectors to Ruby scalars. Existing checks for expected values, numerical invariants, and Ruby API behavior can accompany the R comparison.

## API documentation

Run `bundle exec yard doc` after building the extension. Open `doc/index.html` for the Ruby API and the native `Alglib::Raw` index. The native index reflects the compiled extension and links its matched bindings to the ALGLIB C++ reference. The Documentation workflow publishes the same site from `main`.

## Ruby Gem Release

Update `lib/alglib/version.rb` to an unpublished gem version. When updating ALGLIB itself, update the matching `data/alglib-<version>-files.txt` manifest with the C++ sources, headers, and GPL license texts from the Free Edition archive.

Run the **Release gem** workflow in GitHub Actions to preview a release. It builds the gem in strict mode and verifies the same artifact by installing it on Linux with Ruby 3.1 and 4.1 and on Windows with Ruby 4.1. Publication runs on a pushed `v<version>` tag that matches the gem version. The publish job uses the `release` environment and RubyGems.org Trusted Publishing.

For local verification, extract a fresh copy of ALGLIB and build the gem in strict mode. RubyGems checks that the files listed in the manifest are present during the build.

```sh
bundle exec rake ext:clean_alglib ext:alglib
mkdir -p pkg
version=$(ruby -Ilib -ralglib/version -e 'puts Alglib::VERSION')
gem_file="pkg/alglib4-$version.gem"
gem build --strict alglib4.gemspec --output "$gem_file"
```

Run this check under Ruby 3.1 and Ruby 4.1 using the same gem file. The check inspects the archive and installs it in an empty gem directory, then loads the gem and runs a dense linear solve. Pass a local `rice` gem file as the second argument to test without network access.

```sh
ruby script/check_gem.rb "$gem_file"
```

## Call for committers and owners

This project is looking for a committer and an owner. The original developer, kojix2, is not familiar with the C++ programming language or mathematical calculations. If there is a suitable owner, kojix2 will gladly transfer this project (provided that kojix2 can maintain commit rights).
