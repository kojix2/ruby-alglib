#include "support/arrays.hpp"
#include <complex>
#include <limits>
#include <optional>

namespace ruby_alglib
{
namespace
{
using alglib::ae_int_t;

template <typename Element>
Element read_element(VALUE value)
{
    return Rice::detail::From_Ruby<Element>().convert(value);
}

template <>
bool read_element<bool>(VALUE value)
{
    if (value != Qtrue && value != Qfalse)
    {
        throw std::invalid_argument("expected true or false");
    }
    return value == Qtrue;
}

template <>
alglib::complex read_element<alglib::complex>(VALUE value)
{
    if (RB_TYPE_P(value, RUBY_T_COMPLEX))
    {
        return {read_element<double>(rb_complex_real(value)), read_element<double>(rb_complex_imag(value))};
    }
    return {read_element<double>(value), 0.0};
}

bool primitive_argument(VALUE value)
{
    if (RB_INTEGER_TYPE_P(value) || RB_FLOAT_TYPE_P(value) || NIL_P(value) || value == Qtrue || value == Qfalse)
    {
        return true;
    }
    const auto type = rb_obj_class(value);
    return type == rb_cString || type == rb_cSymbol;
}

template <typename Element, typename Location>
Element read_element_at(VALUE value, Location location)
{
    try
    {
        return read_element<Element>(value);
    }
    catch (const Rice::Exception &error)
    {
        const auto type = error.class_of();
        if ((type == rb_eTypeError || type == rb_eRangeError) && primitive_argument(value))
        {
            throw std::invalid_argument(location() + " conversion failed");
        }
        // User coercion may raise or interrupt the operation. Preserve that Ruby exception.
        throw;
    }
    catch (const std::invalid_argument &error)
    {
        throw std::invalid_argument(location() + " conversion failed: " + error.what());
    }
}

template <typename Vector, typename Element>
Vector read_vector(const Array &values, ae_int_t length, ae_int_t offset = 0)
{
    if (offset < 0 || offset > values.size() || length < 0 || length > values.size() - offset)
    {
        throw std::invalid_argument("requested range exceeds the input array size");
    }
    Vector result;
    result.setlength(length);
    for (ae_int_t index = 0; index < length; ++index)
    {
        result[index] = read_element_at<Element>(values[offset + index].value(), [&] {
            return "Element " + std::to_string(offset + index);
        });
    }
    return result;
}

Array matrix_row(const Array &values, ae_int_t index)
{
    const auto row = values[index];
    if (!RB_TYPE_P(row.value(), RUBY_T_ARRAY))
    {
        throw std::invalid_argument("Row " + std::to_string(index) + " is not an Array");
    }
    return Array(row);
}

template <typename Matrix, typename Element>
Matrix read_matrix(const Array &values, std::optional<MatrixBlock> block = std::nullopt)
{
    ae_int_t rows = values.size();
    ae_int_t columns, row_offset = 0, column_offset = 0;
    if (block)
    {
        check_matrix_block(values, *block);
        rows = block->rows;
        columns = block->columns;
        row_offset = block->row;
        column_offset = block->column;
    }
    else
    {
        columns = rows == 0 ? 0 : matrix_row(values, 0).size();
    }
    Matrix result;
    result.setlength(rows, columns);
    for (ae_int_t i = 0; i < rows; ++i)
    {
        const Array row = matrix_row(values, row_offset + i);
        if (!block && row.size() != columns)
        {
            throw std::invalid_argument("Row " + std::to_string(i) + " size mismatch");
        }
        for (ae_int_t j = 0; j < columns; ++j)
        {
            result[i][j] = read_element_at<Element>(row[column_offset + j].value(), [&] {
                return "Element (" + std::to_string(row_offset + i) + "," + std::to_string(column_offset + j) + ")";
            });
        }
    }
    return result;
}

double ruby_value(double value) { return value; }
ae_int_t ruby_value(ae_int_t value) { return value; }
bool ruby_value(bool value) { return value; }
std::complex<double> ruby_value(const alglib::complex &value) { return {value.x, value.y}; }

void check_output_length(ae_int_t length, ae_int_t available)
{
    if (length < 0 || length > available)
    {
        throw std::length_error("requested output prefix exceeds the native vector length");
    }
}

template <typename Vector>
Array write_vector(const Vector &values, ae_int_t length)
{
    check_output_length(length, values.length());
    Array result = array_with_capacity(length);
    for (ae_int_t index = 0; index < length; ++index)
    {
        result.push(ruby_value(values[index]));
    }
    return result;
}

template <typename Matrix>
Array write_matrix(const Matrix &values)
{
    Array result = array_with_capacity(values.rows());
    for (ae_int_t i = 0; i < values.rows(); ++i)
    {
        Array row = array_with_capacity(values.cols());
        for (ae_int_t j = 0; j < values.cols(); ++j)
        {
            row.push(ruby_value(values[i][j]));
        }
        result.push(row);
    }
    return result;
}
}

alglib::real_1d_array real_vector(const Array &values)
{
    return real_vector(values, values.size());
}

alglib::real_1d_array real_vector(const Array &values, ae_int_t length)
{
    return read_vector<alglib::real_1d_array, double>(values, length);
}

alglib::real_1d_array real_vector_slice(const Array &values, ae_int_t offset, ae_int_t length)
{
    return read_vector<alglib::real_1d_array, double>(values, length, offset);
}

alglib::integer_1d_array integer_vector(const Array &values, ae_int_t length)
{
    return read_vector<alglib::integer_1d_array, ae_int_t>(values, length);
}

alglib::boolean_1d_array boolean_vector(const Array &values, ae_int_t length)
{
    return read_vector<alglib::boolean_1d_array, bool>(values, length);
}

alglib::complex_1d_array complex_vector(const Array &values, ae_int_t length)
{
    return read_vector<alglib::complex_1d_array, alglib::complex>(values, length);
}

alglib::complex_1d_array complex_vector_slice(const Array &values, ae_int_t offset, ae_int_t length)
{
    return read_vector<alglib::complex_1d_array, alglib::complex>(values, length, offset);
}

alglib::real_2d_array real_matrix(const Array &values)
{
    return read_matrix<alglib::real_2d_array, double>(values);
}

alglib::real_2d_array real_matrix(const Array &values, ae_int_t rows, ae_int_t columns)
{
    return real_matrix_block(values, MatrixBlock{rows, columns, 0, 0});
}

alglib::real_2d_array real_matrix(const Array &values, std::optional<ae_int_t> rows,
                                 std::optional<ae_int_t> columns)
{
    if (!rows && !columns)
    {
        return real_matrix(values);
    }
    const auto count = rows.value_or(values.size());
    if (!columns && count > 0 && values.size() > 0)
    {
        columns = matrix_row(values, 0).size();
    }
    return real_matrix(values, count, columns.value_or(0));
}

Array write_vector_buffer(Array output, const alglib::real_1d_array &values)
{
    return write_vector_buffer(output, values, values.length());
}

Array write_vector_buffer(Array output, const alglib::real_1d_array &values, ae_int_t length)
{
    check_output_length(length, values.length());
    Array result;
    if (output.size() > length)
    {
        result = Array(Rice::detail::protect(rb_ary_dup, output.value()));
        for (ae_int_t i = 0; i < length; ++i)
        {
            result[i] = values[i];
        }
    }
    else
    {
        result = to_ruby(values, length);
    }
    Rice::detail::protect(rb_ary_replace, output.value(), result.value());
    return output;
}

Array array_with_capacity(ae_int_t capacity)
{
    if (capacity > (std::numeric_limits<long>::max)())
    {
        throw std::length_error("native array length exceeds Ruby array capacity");
    }
    return Array(static_cast<long>(capacity));
}

Array to_ruby(const alglib_impl::ae_vector &values, ae_int_t length)
{
    if (values.datatype != alglib_impl::DT_REAL || length < 0 || length > values.cnt)
    {
        throw std::runtime_error("invalid native real vector in solver request");
    }
    Array result = array_with_capacity(length);
    for (ae_int_t index = 0; index < length; ++index)
    {
        result.push(values.ptr.p_double[index]);
    }
    return result;
}

alglib::complex_2d_array complex_matrix(const Array &values)
{
    return read_matrix<alglib::complex_2d_array, alglib::complex>(values);
}

alglib::complex_2d_array complex_matrix(const Array &values, ae_int_t rows, ae_int_t columns)
{
    return complex_matrix_block(values, MatrixBlock{rows, columns, 0, 0});
}

alglib::real_2d_array real_matrix_block(const Array &values, MatrixBlock block)
{
    return read_matrix<alglib::real_2d_array, double>(values, block);
}

alglib::complex_2d_array complex_matrix_block(const Array &values, MatrixBlock block)
{
    return read_matrix<alglib::complex_2d_array, alglib::complex>(values, block);
}

void check_matrix_block(const Array &values, MatrixBlock block)
{
    if (block.row < 0 || block.row > values.size() || block.rows < 0 ||
        block.rows > values.size() - block.row || block.column < 0 || block.columns < 0)
    {
        throw std::invalid_argument("requested matrix block exceeds the input size");
    }
    for (ae_int_t i = 0; i < block.rows; ++i)
    {
        const Array row = matrix_row(values, block.row + i);
        if (block.column > row.size() || block.columns > row.size() - block.column)
        {
            throw std::invalid_argument("requested matrix block exceeds row " + std::to_string(block.row + i));
        }
    }
}

alglib::integer_2d_array integer_matrix(const Array &values)
{
    return read_matrix<alglib::integer_2d_array, ae_int_t>(values);
}

alglib::boolean_2d_array boolean_matrix(const Array &values)
{
    return read_matrix<alglib::boolean_2d_array, bool>(values);
}

alglib::boolean_2d_array boolean_matrix(const Array &values, ae_int_t rows, ae_int_t columns)
{
    return read_matrix<alglib::boolean_2d_array, bool>(values, MatrixBlock{rows, columns, 0, 0});
}

Array to_ruby(const alglib::real_1d_array &values)
{
    return to_ruby(values, values.length());
}

Array to_ruby(const alglib::real_1d_array &values, ae_int_t length)
{
    return write_vector(values, length);
}

Array to_ruby(const alglib::integer_1d_array &values)
{
    return write_vector(values, values.length());
}

Array to_ruby(const alglib::boolean_1d_array &values)
{
    return write_vector(values, values.length());
}

Array to_ruby(const alglib::complex_1d_array &values)
{
    return to_ruby(values, values.length());
}

Array to_ruby(const alglib::complex_1d_array &values, ae_int_t length)
{
    return write_vector(values, length);
}

Array to_ruby(const alglib::real_2d_array &values)
{
    return write_matrix(values);
}

Array to_ruby(const alglib::complex_2d_array &values)
{
    return write_matrix(values);
}

Array to_ruby(const alglib::integer_2d_array &values)
{
    return write_matrix(values);
}

Array to_ruby(const alglib::boolean_2d_array &values)
{
    return write_matrix(values);
}
}
