#include "bindings.hpp"
#include "support/arrays.hpp"
#include "support/default_parameters.hpp"
#include "linalg.h"
#include <algorithm>
#include <optional>
#include <utility>
#include <vector>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::integer_1d_array;
using alglib::real_1d_array;
using alglib::sparsematrix;
using Pattern = std::vector<std::pair<ae_int_t, ae_int_t>>;

struct SparseDecompositionAnalysis
{
    alglib::sparsedecompositionanalysis native;
    ae_int_t order = 0;
    Pattern pattern;
};

// Compare the selected triangle in lower-triangular coordinates. This also
// allows reloading the transpose of the stored triangle or another format.
Pattern triangle_pattern(const sparsematrix &matrix, bool upper)
{
    Pattern pattern;
    ae_int_t first = 0;
    ae_int_t second = 0;
    ae_int_t row, column;
    double value;
    while (alglib::sparseenumerate(matrix, first, second, row, column, value))
    {
        if (upper && row <= column)
        {
            pattern.emplace_back(column, row);
        }
        else if (!upper && row >= column)
        {
            pattern.emplace_back(row, column);
        }
    }
    if (upper || !alglib::sparseiscrs(matrix))
    {
        std::sort(pattern.begin(), pattern.end());
    }
    return pattern;
}

Array lu(sparsematrix &matrix, ae_int_t pivot_type)
{
    integer_1d_array row_pivots, column_pivots;
    const bool success = alglib::sparselu(matrix, pivot_type, row_pivots, column_pivots);
    Array result;
    result.push(success);
    result.push(to_ruby(row_pivots));
    result.push(to_ruby(column_pivots));
    return result;
}

bool skyline_cholesky(sparsematrix &matrix, bool upper, std::optional<ae_int_t> size)
{
    const auto rows = alglib::sparsegetnrows(matrix);
    const auto columns = alglib::sparsegetncols(matrix);
    const auto order = size.value_or(rows);
    if (order <= 0 || order > rows || order > columns)
    {
        throw std::invalid_argument("requested skyline factorization order exceeds the matrix size or is empty");
    }
    return alglib::sparsecholeskyskyline(matrix, order, upper);
}

Array pivoted_cholesky(sparsematrix &matrix, bool upper)
{
    integer_1d_array pivots;
    const bool success = alglib::sparsecholeskyp(matrix, upper, pivots);
    Array result;
    result.push(success);
    if (success)
    {
        result.push(to_ruby(pivots));
    }
    else
    {
        result.push(Object(Qnil));
    }
    return result;
}

Array analyze(const sparsematrix &matrix, bool upper, ae_int_t factorization, ae_int_t permutation)
{
    SparseDecompositionAnalysis analysis;
    analysis.order = alglib::sparsegetnrows(matrix);
    if (analysis.order <= 0 || analysis.order != alglib::sparsegetncols(matrix))
    {
        throw std::invalid_argument("sparse Cholesky analysis requires a nonempty square matrix");
    }
    analysis.pattern = triangle_pattern(matrix, upper);
    const bool success = alglib::sparsecholeskyanalyze(matrix, upper, factorization, permutation, analysis.native);

    Array result;
    result.push(success);
    if (success)
    {
        result.push(std::move(analysis), true);
    }
    else
    {
        result.push(Object(Qnil));
    }
    return result;
}

void reload(SparseDecompositionAnalysis &analysis, const sparsematrix &matrix, bool upper)
{
    if (alglib::sparsegetnrows(matrix) != analysis.order || alglib::sparsegetncols(matrix) != analysis.order ||
        triangle_pattern(matrix, upper) != analysis.pattern)
    {
        throw std::invalid_argument("replacement matrix must have the sparsity pattern of the analyzed triangle");
    }
    alglib::sparsecholeskyreload(analysis.native, matrix, upper);
}

Array factorize(SparseDecompositionAnalysis &analysis, bool upper)
{
    sparsematrix factor;
    real_1d_array diagonal;
    integer_1d_array pivots;
    const bool success = alglib::sparsecholeskyfactorize(analysis.native, upper, factor, diagonal, pivots);
    Array result;
    result.push(success);
    if (success)
    {
        result.push(std::move(factor), true);
        result.push(to_ruby(diagonal));
        result.push(to_ruby(pivots));
    }
    else
    {
        result.push(Object(Qnil));
        result.push(Object(Qnil));
        result.push(Object(Qnil));
    }
    return result;
}
}

void bind_sparse_factorization(Module raw)
{
    define_class_under<SparseDecompositionAnalysis>(raw, "SparseDecompositionAnalysis");
    define_class_under<alglib::sparsebuffers>(raw, "SparseBuffers")
        .define_constructor(Constructor<alglib::sparsebuffers>());

    const Arg matrix("matrix"), upper("upper"), analysis("analysis");
    raw.define_module_function("sparselu", &lu, matrix, Arg("pivot_type") = ae_int_t{0})
       .define_module_function("sparsecholesky", with_default_parameters<alglib::sparsecholesky>(), matrix, upper)
       .define_module_function("sparsecholeskyskyline", &skyline_cholesky,
                               matrix, upper, Arg("n") = std::optional<ae_int_t>{})
       .define_module_function("sparsecholeskyp", &pivoted_cholesky, matrix, upper)
       .define_module_function("sparsecholeskyanalyze", &analyze,
                               matrix, upper, Arg("factorization") = ae_int_t{0}, Arg("permutation") = ae_int_t{0})
       .define_module_function("sparsecholeskyreload", &reload, analysis, matrix, upper)
       .define_module_function("sparsecholeskyfactorize", &factorize, analysis, upper);
}
}
