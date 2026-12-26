#include "bindings.hpp"
#include "linear_algebra/sparse/sparse_inputs.hpp"
#include "support/arrays.hpp"
#include "linalg.h"
#include <optional>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::real_2d_array;
using alglib::sparsematrix;
using Length = std::optional<ae_int_t>;

template <void (*function)(const sparsematrix &, const real_1d_array &, real_1d_array &, alglib::xparams),
          bool transpose>
Array multiply_vector(const sparsematrix &matrix, Array input)
{
    const auto size = transpose ? alglib::sparsegetnrows(matrix) : alglib::sparsegetncols(matrix);
    real_1d_array result;
    function(matrix, real_vector(input, size), result, alglib::xdefault);
    return to_ruby(result);
}

Array multiply_both_vectors(const sparsematrix &matrix, Array input)
{
    real_1d_array direct, transposed;
    alglib::sparsemv2(matrix, real_vector(input, alglib::sparsegetncols(matrix)), direct, transposed);
    Array result;
    result.push(to_ruby(direct));
    result.push(to_ruby(transposed));
    return result;
}

Array symmetric_vector(const sparsematrix &matrix, bool upper, Array input)
{
    real_1d_array result;
    alglib::sparsesmv(matrix, upper, real_vector(input, alglib::sparsegetncols(matrix)), result);
    return to_ruby(result);
}

double quadratic_form(const sparsematrix &matrix, bool upper, Array input)
{
    return alglib::sparsevsmv(matrix, upper, real_vector(input, alglib::sparsegetncols(matrix)));
}

void check_vector_range(const Array &values, ae_int_t offset, ae_int_t count)
{
    if (offset < 0 || offset > values.size() || count > values.size() - offset)
    {
        throw std::invalid_argument("requested subvector exceeds the array size");
    }
}

Array write_vector(Array output, const real_1d_array &values, ae_int_t offset)
{
    if (values.length() == 0)
    {
        return output;
    }
    Array replacement(Rice::detail::protect(rb_ary_dup, output.value()));
    for (ae_int_t i = 0; i < values.length(); ++i)
    {
        replacement[offset + i] = values[i];
    }
    Rice::detail::protect(rb_ary_replace, output.value(), replacement.value());
    return output;
}

Array generalized_vector(const sparsematrix &matrix, double alpha, ae_int_t operation, Array input,
                         ae_int_t input_offset, double beta, Array output, ae_int_t output_offset)
{
    if (operation != 0 && operation != 1)
    {
        throw std::invalid_argument("operation must be 0 or 1");
    }
    const auto rows = alglib::sparsegetnrows(matrix);
    const auto columns = alglib::sparsegetncols(matrix);
    const auto input_size = operation == 0 ? columns : rows;
    const auto output_size = operation == 0 ? rows : columns;
    check_vector_range(input, input_offset, input_size);
    check_vector_range(output, output_offset, output_size);

    real_1d_array x, y;
    if (alpha != 0 && output_size != 0)
    {
        x = real_vector_slice(input, input_offset, input_size);
    }
    else
    {
        x.setlength(input_size);
    }
    if (beta != 0)
    {
        y = real_vector_slice(output, output_offset, output_size);
    }
    else
    {
        y.setlength(output_size);
    }

    alglib::sparsegemv(matrix, alpha, operation, x, 0, beta, y, 0);
    return write_vector(output, y, output_offset);
}

template <void (*function)(const sparsematrix &, const real_2d_array &, ae_int_t,
                          real_2d_array &, alglib::xparams)>
Array multiply_matrix(const sparsematrix &matrix, Array input, Length columns)
{
    const auto data = real_matrix(input);
    real_2d_array result;
    function(matrix, data, columns.value_or(data.cols()), result, alglib::xdefault);
    return to_ruby(result);
}

Array multiply_both_matrices(const sparsematrix &matrix, Array input, Length columns)
{
    const auto data = real_matrix(input);
    real_2d_array direct, transposed;
    alglib::sparsemm2(matrix, data, columns.value_or(data.cols()), direct, transposed);
    Array result;
    result.push(to_ruby(direct));
    result.push(to_ruby(transposed));
    return result;
}

Array symmetric_matrix(const sparsematrix &matrix, bool upper, Array input, Length columns)
{
    const auto data = real_matrix(input);
    real_2d_array result;
    alglib::sparsesmm(matrix, upper, data, columns.value_or(data.cols()), result);
    return to_ruby(result);
}

Array triangular_vector(const sparsematrix &matrix, bool upper, bool unit, ae_int_t operation, Array input)
{
    auto values = real_vector(input, alglib::sparsegetncols(matrix));
    real_1d_array result;
    alglib::sparsetrmv(matrix, upper, unit, operation, values, result);
    return to_ruby(result);
}

Array triangular_solve(const sparsematrix &matrix, bool upper, bool unit, ae_int_t operation, Array input)
{
    const auto size = alglib::sparsegetncols(matrix);
    auto values = real_vector(input, size);
    if (!unit && size == alglib::sparsegetnrows(matrix))
    {
        require_initialized_crs(matrix);
        for (ae_int_t i = 0; i < size; ++i)
        {
            if (alglib::sparsegetdiagonal(matrix, i) == 0)
            {
                throw std::invalid_argument("triangular matrix has a zero diagonal entry");
            }
        }
    }
    alglib::sparsetrsv(matrix, upper, unit, operation, values);
    return write_vector(input, values, 0);
}

template <void (*function)(sparsematrix &, const real_1d_array &, alglib::xparams), bool by_row>
void multiply_axis(sparsematrix &matrix, Array input)
{
    const auto size = by_row ? alglib::sparsegetnrows(matrix) : alglib::sparsegetncols(matrix);
    function(matrix, real_vector(input, size), alglib::xdefault);
}

void multiply_rows_and_columns(sparsematrix &matrix, Array rows, Array columns)
{
    const auto row_weights = real_vector(rows, alglib::sparsegetnrows(matrix));
    const auto column_weights = real_vector(columns, alglib::sparsegetncols(matrix));
    alglib::sparsemultiplyrowscolsby(matrix, row_weights, column_weights);
}

Array equilibrate(sparsematrix &matrix, ae_int_t type, bool rows, bool columns, bool columns_first)
{
    real_1d_array row_scales, column_scales;
    alglib::sparsescale(matrix, type, rows, columns, columns_first, row_scales, column_scales);
    Array result;
    result.push(to_ruby(row_scales));
    result.push(to_ruby(column_scales));
    return result;
}
}

void bind_sparse_arithmetic(Module raw)
{
    const Arg matrix("matrix"), input("input"), upper("upper"), unit("unit"), operation("operation");
    const auto columns = Arg("columns") = Length{};

    raw.define_module_function("sparsemv", &multiply_vector<alglib::sparsemv, false>, matrix, input)
       .define_module_function("sparsemtv", &multiply_vector<alglib::sparsemtv, true>, matrix, input)
       .define_module_function("sparsemv2", &multiply_both_vectors, matrix, input)
       .define_module_function("sparsesmv", &symmetric_vector, matrix, upper, input)
       .define_module_function("sparsevsmv", &quadratic_form, matrix, upper, input)
       .define_module_function("sparsegemv", &generalized_vector, matrix, Arg("alpha"), operation, input,
                               Arg("input_offset"), Arg("beta"), Arg("output"), Arg("output_offset"))
       .define_module_function("sparsemm", &multiply_matrix<alglib::sparsemm>, matrix, input, columns)
       .define_module_function("sparsemtm", &multiply_matrix<alglib::sparsemtm>, matrix, input, columns)
       .define_module_function("sparsemm2", &multiply_both_matrices, matrix, input, columns)
       .define_module_function("sparsesmm", &symmetric_matrix, matrix, upper, input, columns)
       .define_module_function("sparsetrmv", &triangular_vector, matrix, upper, unit, operation, input)
       .define_module_function("sparsetrsv", &triangular_solve, matrix, upper, unit, operation, input)
       .define_module_function("sparsemultiplycolsby", &multiply_axis<alglib::sparsemultiplycolsby, false>,
                               matrix, Arg("weights"))
       .define_module_function("sparsemultiplyrowsby", &multiply_axis<alglib::sparsemultiplyrowsby, true>,
                               matrix, Arg("weights"))
       .define_module_function("sparsemultiplyrowscolsby", &multiply_rows_and_columns,
                               matrix, Arg("row_weights"), Arg("column_weights"))
       .define_module_function("sparsescale", &equilibrate,
                               matrix, Arg("type"), Arg("rows"), Arg("columns"), Arg("columns_first"));
}
}
