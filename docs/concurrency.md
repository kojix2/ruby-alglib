# Threads and Ractors

## Ruby threads

Dense `solve_linear`, `least_squares`, and `svd` copy Ruby inputs into native arrays before running the numerical work without the global VM lock (GVL). Other Ruby threads can run during the calculation. Ruby array conversion and construction of the return value run with the GVL. The same applies to the corresponding reported dense solvers and SVD under `Alglib::Raw`.

Give each solve its own mutable solver state, workspace, and output buffers. Callback-based solvers run Ruby callbacks with the GVL and guard an active state against another solve or configuration change. Use a separate seeded generator for each thread when you need reproducible random sequences.

## Progress and cancellation

These native operations allow a second Ruby thread to observe progress while the calculation runs.

| Operation | Progress | Cancellation |
| --- | --- | --- |
| `linlsqrsolvesparse` | `linlsqrpeekiterationscount` | `linlsqrrequesttermination` |
| Hierarchical `rbfbuildmodel` | `rbfpeekprogress` | `rbfrequesttermination` |
| `idwfit` | `idwpeekprogress` | |
| `dfbuilderbuildrandomforest` | `dfbuilderpeekprogress` | |

Send cancellation after the operation starts reporting progress, then wait for the solving thread to finish before reading its results. LSQR takes its own copy of the sparse matrix. Cancelling an RBF rebuild preserves the previously fitted model and its buffers. Create fresh calculation buffers after a successful rebuild.

## Ractors

Call Alglib from the main Ractor. CRuby rejects native calls from a secondary Ractor with `Ractor::UnsafeError`. The extension uses Rice's shared registries and mutable native state. [CRuby C extension documentation](https://docs.ruby-lang.org/en/4.0/extension_rdoc.html)
