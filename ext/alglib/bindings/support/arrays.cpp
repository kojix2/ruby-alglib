#include "support/arrays.hpp"
#include <complex>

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
alglib::complex read_element<alglib::complex>(VALUE value)
{
    if (RB_TYPE_P(value, RUBY_T_COMPLEX))
    {
        return {read_element<double>(rb_complex_real(value)), read_element<double>(rb_complex_imag(value))};
    }
    return {read_element<double>(value), 0.0};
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
        try
        {
            result[index] = read_element<Element>(values[offset + index].value());
        }
        catch (const std::exception &error)
        {
            throw std::invalid_argument("Element " + std::to_string(offset + index)
                                        + " conversion failed: " + error.what());
        }
    }
    return result;
}

Array matrix_row(const Array &values, ae_int_t index)
{
    const auto row = values[index];
    if (row.rb_type() != RUBY_T_ARRAY)
    {
        throw std::invalid_argument("Row " + std::to_string(index) + " is not an Array");
    }
    return Array(row);
}

template <typename Matrix, typename Element>
Matrix read_matrix(const Array &values)
{
    const ae_int_t rows = values.size();
    const ae_int_t columns = rows == 0 ? 0 : matrix_row(values, 0).size();
    Matrix result;
    result.setlength(rows, columns);
    for (ae_int_t i = 0; i < rows; ++i)
    {
        const Array row = matrix_row(values, i);
        if (row.size() != columns)
        {
            throw std::invalid_argument("Row " + std::to_string(i) + " size mismatch");
        }
        for (ae_int_t j = 0; j < columns; ++j)
        {
            try
            {
                result[i][j] = read_element<Element>(row[j].value());
            }
            catch (const std::exception &error)
            {
                throw std::invalid_argument("Element (" + std::to_string(i) + "," + std::to_string(j)
                                            + ") conversion failed: " + error.what());
            }
        }
    }
    return result;
}

double ruby_value(double value) { return value; }
ae_int_t ruby_value(ae_int_t value) { return value; }
std::complex<double> ruby_value(const alglib::complex &value) { return {value.x, value.y}; }

template <typename Vector>
Array write_vector(const Vector &values, ae_int_t length)
{
    if (length < 0 || length > values.length())
    {
        throw std::length_error("requested output prefix exceeds the native vector length");
    }
    Array result(static_cast<long>(length));
    for (ae_int_t index = 0; index < length; ++index)
    {
        result.push(ruby_value(values[index]));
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

alglib::complex_1d_array complex_vector(const Array &values, ae_int_t length)
{
    return read_vector<alglib::complex_1d_array, alglib::complex>(values, length);
}

alglib::real_2d_array real_matrix(const Array &values)
{
    return read_matrix<alglib::real_2d_array, double>(values);
}

alglib::complex_2d_array complex_matrix(const Array &values)
{
    return read_matrix<alglib::complex_2d_array, alglib::complex>(values);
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
    Array result(static_cast<long>(values.rows()));
    for (ae_int_t i = 0; i < values.rows(); ++i)
    {
        Array row(static_cast<long>(values.cols()));
        for (ae_int_t j = 0; j < values.cols(); ++j)
        {
            row.push(values[i][j]);
        }
        result.push(row);
    }
    return result;
}
}
