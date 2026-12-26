#pragma once

#include "linear_algebra/dense/dense_inputs.hpp"

namespace ruby_alglib::matrix_blocks
{
using namespace dense_inputs;

template <typename Matrix>
using Vector = std::conditional_t<std::is_same_v<Matrix, RealMatrix>,
                                  alglib::real_1d_array, alglib::complex_1d_array>;

template <typename Matrix>
Matrix read_block(const Array &input, MatrixBlock block)
{
    if constexpr (std::is_same_v<Matrix, RealMatrix>)
    {
        return real_matrix_block(input, block);
    }
    else
    {
        return complex_matrix_block(input, block);
    }
}

template <typename Matrix>
Vector<Matrix> read_slice(const Array &input, ae_int_t offset, ae_int_t count)
{
    if constexpr (std::is_same_v<Matrix, RealMatrix>)
    {
        return real_vector_slice(input, offset, count);
    }
    else
    {
        return complex_vector_slice(input, offset, count);
    }
}

inline void check_slice_size(const Array &values, ae_int_t offset, ae_int_t count)
{
    if (offset < 0 || offset > values.size() || count < 0 || count > values.size() - offset)
    {
        throw std::invalid_argument("requested subvector exceeds the array size");
    }
}

template <typename Matrix>
Matrix output_block(const Array &output, MatrixBlock block, bool preserve_values)
{
    Rice::detail::protect(rb_check_frozen, output.value());
    if (preserve_values)
    {
        return read_block<Matrix>(output, block);
    }
    check_matrix_block(output, block);
    Matrix matrix;
    matrix.setlength(block.rows, block.columns);
    return matrix;
}

template <typename Matrix>
Matrix read_triangle(const Array &input, MatrixBlock block, bool upper, bool unit = false)
{
    check_matrix_block(input, block);
    Matrix matrix;
    matrix.setlength(block.rows, block.columns);
    for (ae_int_t i = 0; i < block.rows; ++i)
    {
        const auto first = upper ? i + unit : 0;
        const auto past_last = upper ? block.columns : i + 1 - unit;
        const auto values = read_slice<Matrix>(Array(input[block.row + i]), block.column + first, past_last - first);
        for (ae_int_t j = first; j < past_last; ++j)
        {
            matrix[i][j] = values[j - first];
        }
    }
    return matrix;
}

template <typename Matrix>
void check_operation(ae_int_t operation, bool allow_conjugate = true)
{
    const ae_int_t highest = allow_conjugate && std::is_same_v<Matrix, ComplexMatrix> ? 2 : 1;
    if (operation < 0 || operation > highest)
    {
        throw std::invalid_argument("unsupported matrix operation");
    }
}

template <typename Matrix>
Array write_block(Array output, const Matrix &matrix, MatrixBlock block, Portion portion = Portion::All)
{
    if (block.rows == 0 || block.columns == 0)
    {
        return output;
    }
    Array replacement(Rice::detail::protect(rb_ary_dup, output.value()));
    for (ae_int_t i = 0; i < block.rows; ++i)
    {
        Array row(Rice::detail::protect(rb_ary_dup, output[block.row + i].value()));
        const ae_int_t first = portion == Portion::Upper ? i : 0;
        const ae_int_t past_last = portion == Portion::Lower ? i + 1 : block.columns;
        for (ae_int_t j = first; j < past_last; ++j)
        {
            row[block.column + j] = ruby_number(matrix[i][j]);
        }
        replacement[block.row + i] = row;
    }
    Rice::detail::protect(rb_ary_replace, output.value(), replacement.value());
    return output;
}

template <typename T>
Array write_slice(Array output, const T &values, ae_int_t offset)
{
    if (values.length() == 0)
    {
        return output;
    }
    Array replacement(Rice::detail::protect(rb_ary_dup, output.value()));
    for (ae_int_t i = 0; i < values.length(); ++i)
    {
        replacement[offset + i] = ruby_number(values[i]);
    }
    Rice::detail::protect(rb_ary_replace, output.value(), replacement.value());
    return output;
}
}
