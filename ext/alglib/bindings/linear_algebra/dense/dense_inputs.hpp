#pragma once

#include "support/arrays.hpp"
#include <algorithm>
#include <optional>
#include <type_traits>

namespace ruby_alglib::dense_inputs
{
using alglib::ae_int_t;
using RealMatrix = alglib::real_2d_array;
using ComplexMatrix = alglib::complex_2d_array;
using Length = std::optional<ae_int_t>;

template <typename Matrix>
Matrix read_matrix(Array values)
{
    if constexpr (std::is_same_v<Matrix, RealMatrix>)
    {
        return real_matrix(values);
    }
    else
    {
        return complex_matrix(values);
    }
}

inline double ruby_number(double value) { return value; }
inline std::complex<double> ruby_number(const alglib::complex &value) { return {value.x, value.y}; }

inline ae_int_t dimension(Length size, ae_int_t limit, ae_int_t minimum = 1)
{
    const ae_int_t result = size.value_or(limit);
    if (result < minimum || result > limit)
    {
        throw std::invalid_argument("requested matrix dimensions exceed the input size or are empty");
    }
    return result;
}

template <typename Matrix>
ae_int_t square_dimension(const Matrix &matrix, Length size, ae_int_t minimum = 1)
{
    if (!size && matrix.rows() != matrix.cols())
    {
        throw std::invalid_argument("the matrix must be square when n is omitted");
    }
    return dimension(size, std::min(matrix.rows(), matrix.cols()), minimum);
}

template <typename Matrix>
Matrix read_block(const Array &input, ae_int_t rows, ae_int_t columns)
{
    if constexpr (std::is_same_v<Matrix, RealMatrix>)
    {
        return real_matrix(input, rows, columns);
    }
    else
    {
        return complex_matrix(input, rows, columns);
    }
}

template <typename Matrix>
Matrix read_system(const Array &input, Length n)
{
    if (n)
    {
        const ae_int_t order = dimension(n, input.size());
        return read_block<Matrix>(input, order, order);
    }
    Matrix matrix = read_matrix<Matrix>(input);
    square_dimension(matrix, n);
    return matrix;
}

enum class Portion { All, Upper, Lower };

inline Portion triangle(bool upper) { return upper ? Portion::Upper : Portion::Lower; }

template <typename Matrix>
void replace_region(Array values, const Matrix &matrix, ae_int_t rows, ae_int_t columns,
                    Portion portion = Portion::All, bool keep_diagonal = false)
{
    Array result(Rice::detail::protect(rb_ary_dup, values.value()));
    for (ae_int_t i = 0; i < rows; ++i)
    {
        Array row(Rice::detail::protect(rb_ary_dup, values[i].value()));
        const ae_int_t start = portion == Portion::Upper ? i : 0;
        const ae_int_t end = portion == Portion::Lower ? i + 1 : columns;
        for (ae_int_t j = start; j < end; ++j)
        {
            if (!keep_diagonal || i != j)
            {
                row[j] = ruby_number(matrix[i][j]);
            }
        }
        result[i] = row;
    }
    Rice::detail::protect(rb_ary_replace, values.value(), result.value());
}

inline alglib::integer_1d_array lu_pivots(Array values, ae_int_t n)
{
    if (values.size() < n)
    {
        throw std::invalid_argument("the LU pivot array is shorter than the matrix order");
    }
    auto pivots = integer_vector(values, n);
    for (ae_int_t i = 0; i < n; ++i)
    {
        if (pivots[i] < i || pivots[i] >= n)
        {
            throw std::invalid_argument("each LU pivot must be between its row and the final matrix row");
        }
    }
    return pivots;
}

}
