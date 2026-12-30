#include "bindings.hpp"
#include "support/array_input.hpp"
#include "support/numerical_results.hpp"
#include "dataanalysis.h"
#include <cmath>
#include <optional>
#include <type_traits>

namespace ruby_alglib
{
using namespace Rice;
namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::real_2d_array;
using Length = std::optional<ae_int_t>;

struct Dimensions
{
    ae_int_t rows;
    ae_int_t columns;
};

Dimensions dense_dimensions(const real_2d_array &data, Length rows, Length columns)
{
    const ae_int_t n = rows.value_or(data.rows());
    const ae_int_t m = columns.value_or(data.cols());
    if (n < 0 || m < 1 || n > data.rows() || (n > 0 && m > data.cols()))
    {
        throw std::invalid_argument("requested PCA dimensions exceed the input size or have no variables");
    }
    return {n, m};
}

Hash basis_result(const real_1d_array &variances, const real_2d_array &basis)
{
    if (!finite_vector(variances) || !finite_matrix(basis))
    {
        throw Rice::Exception(rb_eFloatDomainError, "PCA produced a nonfinite variance or component");
    }
    Hash result;
    result["s2"] = to_ruby(variances);
    result["v"] = to_ruby(basis);
    return result;
}

Hash build_basis(Object observations, Length rows, Length columns)
{
    const auto data = input_matrix(observations);
    const auto [n, m] = dense_dimensions(data, rows, columns);
    real_1d_array variances;
    real_2d_array basis;
    alglib::pcabuildbasis(data, n, m, variances, basis);
    return basis_result(variances, basis);
}

template <typename Matrix>
Hash truncated_basis(const Matrix &data, ae_int_t rows, ae_int_t columns, ae_int_t components,
                     double eps, ae_int_t max_iterations)
{
    if (components < 1 || components > columns || max_iterations < 0 || eps < 0 || !std::isfinite(eps))
    {
        throw std::invalid_argument("invalid component count, precision, or iteration limit for truncated PCA");
    }

    real_1d_array variances;
    real_2d_array basis;
    if (rows == 0)
    {
        // ALGLIB 4.08 fills nvars variances in its zero-observation branch,
        // even when the result has only nneeded entries.
        variances.setlength(components);
        basis.setlength(columns, components);
        for (ae_int_t col = 0; col < components; ++col)
        {
            variances[col] = 0.0;
        }
        for (ae_int_t row = 0; row < columns; ++row)
        {
            for (ae_int_t col = 0; col < components; ++col)
            {
                basis[row][col] = row == col ? 1.0 : 0.0;
            }
        }
    }
    else if constexpr (std::is_same_v<Matrix, alglib::sparsematrix>)
    {
        alglib::pcatruncatedsubspacesparse(data, rows, columns, components, eps, max_iterations, variances, basis);
    }
    else
    {
        alglib::pcatruncatedsubspace(data, rows, columns, components, eps, max_iterations, variances, basis);
    }
    return basis_result(variances, basis);
}

Hash dense_truncated(Object observations, ae_int_t components, double eps, ae_int_t max_iterations,
                     Length rows, Length columns)
{
    const auto data = input_matrix(observations);
    const auto [n, m] = dense_dimensions(data, rows, columns);
    return truncated_basis(data, n, m, components, eps, max_iterations);
}

Hash sparse_truncated(const alglib::sparsematrix &data, ae_int_t components, double eps, ae_int_t max_iterations)
{
    const auto rows = alglib::sparsegetnrows(data);
    const auto columns = alglib::sparsegetncols(data);
    return truncated_basis(data, rows, columns, components, eps, max_iterations);
}
}

void bind_pca(Module raw)
{
    const auto eps = Arg("eps") = 0.0;
    const auto iterations = Arg("max_iterations") = ae_int_t{0};
    const auto rows = Arg("rows") = Length{};
    const auto columns = Arg("columns") = Length{};

    raw.define_module_function("pcabuildbasis", &build_basis, Arg("observations"),
                               rows, columns)
       .define_module_function("pcatruncatedsubspace", &dense_truncated, Arg("observations"), Arg("components"),
                               eps, iterations, rows, columns)
       .define_module_function("pcatruncatedsubspacesparse", &sparse_truncated, Arg("observations"), Arg("components"),
                               eps, iterations);
}
}
