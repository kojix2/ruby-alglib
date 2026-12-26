#include "alglib_converters.h"

namespace
{
alglib::complex complex_value(VALUE value)
{
    if (RB_TYPE_P(value, RUBY_T_COMPLEX))
    {
        const double real = Rice::detail::From_Ruby<double>().convert(rb_complex_real(value));
        const double imaginary = Rice::detail::From_Ruby<double>().convert(rb_complex_imag(value));
        return alglib::complex(real, imaginary);
    }
    return alglib::complex(Rice::detail::From_Ruby<double>().convert(value), 0.0);
}
}

alglib::real_1d_array ruby_array_to_real_1d_array(Array ruby_array)
{
    // Call the template function for real_1d_array and double
    return ruby_array_to_alglib_1d_array<alglib::real_1d_array, double>(ruby_array);
}

alglib::real_1d_array ruby_array_prefix_to_real_1d_array(Array values, alglib::ae_int_t length)
{
    if (length < 0 || length > values.size())
    {
        throw std::invalid_argument("requested prefix exceeds the input array size");
    }
    Array prefix(Rice::detail::protect(rb_ary_subseq, values.value(), 0L, static_cast<long>(length)));
    return ruby_array_to_real_1d_array(prefix);
}

alglib::integer_1d_array ruby_array_to_integer_1d_array(Array ruby_array)
{
    return ruby_array_to_alglib_1d_array<alglib::integer_1d_array, alglib::ae_int_t>(ruby_array);
}

Array real_1d_array_to_ruby_array(const alglib::real_1d_array &arr)
{
    // Call the template function for real_1d_array
    return alglib_1d_array_to_ruby_array<alglib::real_1d_array>(arr);
}

Array integer_1d_array_to_ruby_array(const alglib::integer_1d_array &arr)
{
    // Call the template function for integer_1d_array
    return alglib_1d_array_to_ruby_array<alglib::integer_1d_array>(arr);
}

alglib::real_2d_array ruby_array_to_real_2d_array(Array ruby_array)
{
    // Call the template function for real_2d_array and double
    return ruby_array_to_alglib_2d_array<alglib::real_2d_array, double>(ruby_array);
}

alglib::complex_2d_array ruby_array_to_complex_2d_array(Array ruby_array)
{
    return ruby_array_to_alglib_2d_array<alglib::complex_2d_array, alglib::complex>(ruby_array);
}

alglib::integer_2d_array ruby_array_to_integer_2d_array(Array ruby_array)
{
    return ruby_array_to_alglib_2d_array<alglib::integer_2d_array, alglib::ae_int_t>(ruby_array);
}

Array real_2d_array_to_ruby_array(const alglib::real_2d_array &real_array)
{
    // Call the template function for real_2d_array
    return alglib_2d_array_to_ruby_array<alglib::real_2d_array>(real_array);
}

Array integer_2d_array_to_ruby_array(const alglib::integer_2d_array &arr)
{
    // Call the template function for integer_2d_array
    return alglib_2d_array_to_ruby_array<alglib::integer_2d_array>(arr);
}

alglib::complex_1d_array ruby_array_to_complex_1d_array(const Array &values, alglib::ae_int_t length)
{
    if (length < 0 || length > values.size())
    {
        throw std::invalid_argument("complex array length exceeds the input size");
    }
    alglib::complex_1d_array result;
    result.setlength(length);
    for (alglib::ae_int_t index = 0; index < length; ++index)
    {
        result[index] = complex_value(values[index].value());
    }
    return result;
}

Array complex_1d_array_to_ruby_array(const alglib::complex_1d_array &values)
{
    return complex_1d_prefix_to_ruby_array(values, values.length());
}

Array real_1d_prefix_to_ruby_array(const alglib::real_1d_array &values, alglib::ae_int_t length)
{
    Array result(static_cast<long>(length));
    for (alglib::ae_int_t index = 0; index < length; ++index)
    {
        result.push(values[index]);
    }
    return result;
}

Array complex_1d_prefix_to_ruby_array(const alglib::complex_1d_array &values, alglib::ae_int_t length)
{
    Array result(static_cast<long>(length));
    for (alglib::ae_int_t index = 0; index < length; ++index)
    {
        const alglib::complex &value = values[index];
        result.push(std::complex<double>(value.x, value.y));
    }
    return result;
}

/**
 * @brief Template implementation: Convert a Ruby Array to an ALGLIB 1D array.
 */
template <typename AlglibArray, typename CType>
AlglibArray ruby_array_to_alglib_1d_array(Array ruby_array)
{
    AlglibArray result;
    result.setlength(ruby_array.size());
    for (size_t i = 0; i < ruby_array.size(); ++i)
    {
        try
        {
            result[i] = Rice::detail::From_Ruby<CType>().convert(ruby_array[i].value());
        }
        catch (const std::exception &e)
        {
            throw std::invalid_argument(
                "ruby_array_to_alglib_1d_array: Element " + std::to_string(i) +
                " conversion failed: " + e.what());
        }
    }
    return result;
}

/**
 * @brief Template implementation: Convert an ALGLIB 1D array to a Ruby Array.
 */
template <typename AlglibArray>
Array alglib_1d_array_to_ruby_array(const AlglibArray &arr)
{
    Array ruby_array;
    for (alglib::ae_int_t i = 0; i < arr.length(); ++i)
    {
        ruby_array.push(arr[i]);
    }
    return ruby_array;
}

/**
 * @brief Template implementation: Convert a Ruby 2D Array (Array of Arrays) to an ALGLIB 2D array.
 */
template <typename Alglib2DArray, typename CType>
Alglib2DArray ruby_array_to_alglib_2d_array(Array ruby_array)
{
    if (ruby_array.size() == 0)
    {
        // Return an empty ALGLIB 2D array (0x0)
        Alglib2DArray result;
        result.setlength(0, 0);
        return result;
    }
    alglib::ae_int_t rows = ruby_array.size();
    Array first_row;
    try
    {
        first_row = Rice::detail::From_Ruby<Array>().convert(ruby_array.call("first"));
    }
    catch (const std::exception &e)
    {
        throw std::invalid_argument("ruby_array_to_alglib_2d_array: First row is not an Array: " + std::string(e.what()));
    }
    alglib::ae_int_t cols = first_row.size();

    Alglib2DArray result;
    result.setlength(rows, cols);

    for (alglib::ae_int_t i = 0; i < rows; ++i)
    {
        Array row;
        try
        {
            row = Rice::detail::From_Ruby<Array>().convert(ruby_array[i].value());
        }
        catch (const std::exception &e)
        {
            throw std::invalid_argument(
                "ruby_array_to_alglib_2d_array: Row " + std::to_string(i) +
                " is not an Array: " + e.what());
        }
        if (row.size() != cols)
        {
            throw std::invalid_argument(
                "ruby_array_to_alglib_2d_array: Row " + std::to_string(i) +
                " size mismatch: expected " + std::to_string(cols) +
                ", got " + std::to_string(row.size()));
        }
        for (alglib::ae_int_t j = 0; j < cols; ++j)
        {
            try
            {
                if constexpr (std::is_same_v<CType, alglib::complex>)
                {
                    result[i][j] = complex_value(row[j].value());
                }
                else
                {
                    result[i][j] = Rice::detail::From_Ruby<CType>().convert(row[j].value());
                }
            }
            catch (const std::exception &e)
            {
                throw std::invalid_argument(
                    "ruby_array_to_alglib_2d_array: Element (" +
                    std::to_string(i) + "," + std::to_string(j) +
                    ") conversion failed: " + e.what());
            }
        }
    }
    return result;
}

/**
 * @brief Template implementation: Convert an ALGLIB 2D array to a Ruby 2D Array (Array of Arrays).
 */
template <typename Alglib2DArray>
Array alglib_2d_array_to_ruby_array(const Alglib2DArray &arr)
{
    Array result;
    for (alglib::ae_int_t i = 0; i < arr.rows(); ++i)
    {
        Array row;
        for (alglib::ae_int_t j = 0; j < arr.cols(); ++j)
        {
            row.push(arr[i][j]);
        }
        result.push(row);
    }
    return result;
}

/**
 * @brief Explicit template instantiations for 1D/2D real/integer ALGLIB arrays.
 * This ensures symmetric conversion support for both real and integer types.
 */

// 1D real
template alglib::real_1d_array ruby_array_to_alglib_1d_array<alglib::real_1d_array, double>(Array);
template Array alglib_1d_array_to_ruby_array<alglib::real_1d_array>(const alglib::real_1d_array &);

// 1D integer
template alglib::integer_1d_array ruby_array_to_alglib_1d_array<alglib::integer_1d_array, alglib::ae_int_t>(Array);
template Array alglib_1d_array_to_ruby_array<alglib::integer_1d_array>(const alglib::integer_1d_array &);

// 2D real
template alglib::real_2d_array ruby_array_to_alglib_2d_array<alglib::real_2d_array, double>(Array);
template Array alglib_2d_array_to_ruby_array<alglib::real_2d_array>(const alglib::real_2d_array &);

// 2D integer
template alglib::integer_2d_array ruby_array_to_alglib_2d_array<alglib::integer_2d_array, alglib::ae_int_t>(Array);
template Array alglib_2d_array_to_ruby_array<alglib::integer_2d_array>(const alglib::integer_2d_array &);
