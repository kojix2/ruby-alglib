# High-level API coverage

Coverage answers a question for each native function. Can a caller accomplish its purpose through the [Ruby API](ruby-api.md) without managing the underlying `Alglib::Raw` interface?

## What counts

Count each distinct public function name present in both the pinned ALGLIB C++ reference and public headers once. Overloads, multiple Ruby entry points and additional tests do not increase the count. Types and header-only candidates stay outside the calculation.

**Workflow coverage** = (`mapped` + `internal` + `unnecessary`) / (all functions − `excluded`).

**Direct coverage** = `mapped` / all functions. To see the effect of exclusions, also divide the workflow numerator by all functions.

The inventory describes supported operations. A score of 100% means every eligible name has a mapping or a reviewed rationale. It gives no assurance about execution coverage, every argument combination, or identical allocation and performance characteristics.

## How to classify a function

Read the native contract and identify the result, configuration choice or state transition it provides. Apply the first matching rule.

| Status | Decision rule | Example |
| --- | --- | --- |
| `mapped` | A public Ruby method uses the binding, possibly through a helper or an option. Record the Ruby entry point and its tests. | The `scale:` option of `Alglib.minimize_lbfgs` uses `minlbfgssetscale`. |
| `internal` | The operation is part of a higher-level workflow or its result is available through equivalent Ruby operations. Identify the workflow and how to obtain the result. | `NearestNeighbors#errors` calls `knnallerrors` once. Its `rms` field supplies the result of `knnrmserror`. |
| `unnecessary` | Ruby removes the need for the separate operation. Examples include caller-owned buffers, object lifetime, binding diagnostics and obsolete settings with no effect. | `minlbfgsresultsbuf` reuses output storage. `minimize_lbfgs` returns the solution and report directly. |
| `excluded` | Preserving the operation would require a different interaction model or exposing native state or storage invariants. Explain the specific obstacle. | `sparsecholeskyreload` requires a retained symbolic analysis and an identical sparsity pattern across matrices. |
| `uncovered` | No rule above applies, or evidence is missing. Keep the function in the denominator while it awaits implementation or review. | A new Raw-only solver option that changes the result and has no Ruby equivalent starts here. |

### Resolving borderline cases

- **Internal or unnecessary?** With `minlbfgsiteration`, the solver still performs the iterations and calls the user's block. This is internal. With `minlbfgsresultsbuf`, the caller has no buffer to manage. This is unnecessary.
- **Internal or excluded?** A solver that accepts a complete sparse matrix cannot by itself stand in for a matrix-free operator. The `sparsesolveroocstart` protocol lets the caller supply products through a request loop. That protocol is excluded.
- **Excluded or uncovered?** A missing keyword, uncommon use case or lack of a test alone does not justify exclusion. If an option changes a numerical choice a caller could reasonably make, leave it uncovered until exposed or shown to be equivalent.

## Reproduce the report

Run these commands from a source checkout with the development dependencies installed.

```sh
bundle exec rake api:workflows
DETAILS=1 bundle exec rake api:workflows > workflow-coverage.tsv
```

The report has one row per native function with its name, status and either Ruby paths or a rationale. An uncovered row has an empty final field.

For example, the ALGLIB 4.08.0 inventory at commit `9f3e883` has 1,404 functions. Of these, 966 are mapped, 214 internal, 151 unnecessary, 73 excluded and none uncovered. Direct coverage is 966 / 1,404 (68.8%). The 1,331 covered functions represent 94.8% of all functions and 100% of the 1,331 eligible functions.

## Maintain the classification

1. Record native names, Ruby paths and test files in `data/api_bindings.tsv`. The report derives `mapped` from function rows with a path outside `Alglib::Raw.`. Verify that the implementation uses the binding and that tests exercise the claimed behavior.
2. For Raw-only functions, record reviewed decisions in `data/workflow_coverage.tsv`. Its three tab-separated fields are `status`, `reason` and `functions`. List exact names separated by spaces. Group names only when the same reason applies to each. Use only `internal`, `unnecessary` or `excluded` here. Leave unreviewed names out so they appear as `uncovered`.
3. Remove a prior classification when adding a direct mapping. Revisit the rationale when an upstream contract or Ruby workflow changes. A name suffix alone cannot establish equivalence.
4. After [building the extension](development.md#installation), run `bundle exec rake api:check` and inspect the detailed report. The check validates bindings and rejects unknown names, duplicate classifications, mapping conflicts and blank reasons. Reviewers assess whether each rationale still holds. An uncovered function lowers the score without failing the check.
