# Raw data analysis

See the [Raw API guide](../raw-api.md) for other binding families.

## KD-tree spatial search

```ruby
raw = Alglib::Raw
tree = raw.kdtreebuildtagged([[0, 0, 10], [1, 1, 20]], [123, 456], 2, 1, 2)
raw.kdtreequeryknn(tree, [0, 0], 1) # => 1
raw.kdtreequeryresultsxy(tree)      # => [[0.0, 0.0, 10.0]]
raw.kdtreequeryresultstags(tree)    # => [123]
```

Each row starts with `nx` coordinates followed by `ny` payload values. Norms `0`, `1`, and `2` select maximum, Manhattan, and Euclidean distance. Setting the trailing `self_match` argument to `false` excludes points at zero distance. Approximate queries take `eps` before `self_match`.

Queries return the number of matches. The `kdtreetsquery*` methods keep results in a request buffer created for the same tree by `kdtreecreaterequestbuffer`. Result methods accept an optional output array and overwrite its leading entries when it fits. The `i` variants return a fresh array sized to the result. Use `kdtreeserialize` and `kdtreeunserialize` to transfer a tree in ALGLIB's text format.

## Data analysis operations

- `pcabuildbasis` returns a complete PCA basis. `Alglib.pca_build_basis` forwards to this method.
- `Alglib::Raw.pcatruncatedsubspace(data, components)` returns the leading components of a dense data matrix.
- `Alglib::Raw.pcatruncatedsubspacesparse(matrix, components)` accepts a `SparseMatrix`. Both truncated methods return `s2` variances and `v` basis vectors as columns.
- `fisherlda` returns the leading discriminant direction and `fisherldan` returns the full basis as columns. Each sample row ends with its class label.
- `filtersma`, `filterema`, and `filterlrma` update a Ruby array with the simple, exponential, or linear-regression moving average. Pass a sample count to filter only the leading entries.
- `clusterizercreate` initializes hierarchical and k-means clustering. Supply point rows with `clusterizersetpoints` or one triangle of a distance matrix with `clusterizersetdistances`. The hierarchical report supports cuts by cluster count, distance, or correlation, and the k-means report exposes centers and point assignments.
- `lrbuild` and its variants fit linear regression and return `[model, report]`. Each training row ends with its dependent variable. `model.call(features)` predicts a value and `lrunpack` returns the slopes followed by the intercept. The `s` variants accept observation standard deviations and the `z` variants fix the intercept at zero.
- `mnltrainh` fits a multinomial logistic model and returns `[status, model, report]`. `model.call(features)` returns class probabilities. `mnlpack` and `mnlunpack` work with the coefficient matrix, and the `mnl` error methods evaluate predictions on labeled samples.
- `dsoptimalsplit2` finds a binary threshold and its class probabilities. `dsoptimalsplit2fast` returns its training and cross-validation errors followed by the sorted attribute and label arrays.
- `knnbuildercreate` initializes k-nearest-neighbor classification or regression. Supply a dataset with `knnbuildersetdatasetcls` or `knnbuildersetdatasetreg`, then build with `knnbuilderbuildknnmodel`. The model returns class probabilities or predicted values. `knncreatebuffer` creates a reusable evaluation buffer for that model.

## Markov chain Monte Carlo

```ruby
raw = Alglib::Raw
state = raw.mcmccreate1([0.0], 0.5)
raw.mcmcsetalgogaussian(state, 4, 1000, [[1.0]], true)
raw.mcmcsetseed(state, 1234)
raw.mcmcrun(state, ->(x) { -0.5 * x.first**2 })
samples, count, report = raw.mcmcresults(state)
```

Each sample row contains the walker coordinates followed by its log likelihood. `mcmcsetxrep` enables the optional progress callback. Read `mcmcresults` or request termination from that callback. Use `mcmcrestart` to start a new sampling session from the current walker population. The stepwise interface returns `[:log_likelihood, point]` or `[:progress, point, value]` and returns `nil` at completion. Supply the computed likelihood to the next call after a likelihood request.

## Statistics

Descriptive statistics, correlation, and hypothesis tests are available under their ALGLIB names. Vector methods accept optional prefix lengths. `rankdata` and `rankdatacentered` update the supplied matrix. See the [statistics section of the Ruby API guide](../ruby-api.md#statistics) for Ruby entry points.
