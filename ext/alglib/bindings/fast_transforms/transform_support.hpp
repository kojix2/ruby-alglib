#pragma once

#include "support/numerical_results.hpp"
#include <type_traits>

namespace ruby_alglib::fast_transforms
{
using alglib::ae_int_t;
using RealVector = alglib::real_1d_array;
using ComplexVector = alglib::complex_1d_array;
using Length = std::optional<ae_int_t>;

template <typename Vector>
void check_transform_result(const Vector &values, ae_int_t size)
{
    if (size > values.length())
    {
        throw std::runtime_error("transform returned less data than expected");
    }
    for (ae_int_t i = 0; i < size; ++i)
    {
        if (!finite_number(values[i]))
        {
            throw Rice::Exception(rb_eFloatDomainError, "transform produced a nonfinite value");
        }
    }
}

template <typename Vector>
Vector read_vector(Array values, ae_int_t length)
{
    if constexpr (std::is_same_v<Vector, RealVector>)
    {
        return real_vector(values, length);
    }
    else
    {
        return complex_vector(values, length);
    }
}

template <typename Vector>
struct TransformBuffer
{
    Vector storage;
    ae_int_t size = 0;

    ae_int_t length() const { return size; }
    ae_int_t capacity() const { return storage.length(); }
    Array to_a() const { return to_ruby(storage, size); }
};

inline ae_int_t input_length(const Array &values, Length length)
{
    const ae_int_t size = length.value_or(values.size());
    if (size <= 0 || size > values.size())
    {
        throw std::invalid_argument("transform length must be between 1 and the input array size");
    }
    return size;
}
}
