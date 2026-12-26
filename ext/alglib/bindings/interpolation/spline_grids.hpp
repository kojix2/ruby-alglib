#pragma once

#include "interpolation/inputs.hpp"
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <vector>

namespace ruby_alglib::spline_grids
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using interpolation_inputs::Length;

inline ae_int_t element_count(std::initializer_list<ae_int_t> dimensions,
                              ae_int_t bytes_per_element = sizeof(double))
{
    constexpr auto largest = std::numeric_limits<ae_int_t>::max();
    const auto limit = (largest - 64) / bytes_per_element;
    ae_int_t count = 1;
    for (const auto dimension : dimensions)
    {
        if (dimension <= 0)
        {
            throw std::invalid_argument("grid dimensions and component count must be positive");
        }
        if (count > limit / dimension)
        {
            throw std::range_error("grid size exceeds the native storage range");
        }
        count *= dimension;
    }
    return count;
}

inline void check_axis(const double *values, ae_int_t length)
{
    if (length < 2)
    {
        throw std::invalid_argument("each grid axis requires at least two nodes");
    }
    std::vector<double> sorted(values, values + length);
    if (!std::all_of(sorted.begin(), sorted.end(), [](double value) { return std::isfinite(value); }))
    {
        throw std::invalid_argument("grid nodes must be finite");
    }
    std::sort(sorted.begin(), sorted.end());
    if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
    {
        throw std::invalid_argument("grid nodes on each axis must be distinct");
    }
}

inline real_1d_array read_axis(Array values, Length count)
{
    const auto native = real_vector(values, count.value_or(values.size()));
    check_axis(native.getcontent(), native.length());
    return native;
}

inline Array write_buffer(Array output, const real_1d_array &values)
{
    Array result;
    if (output.size() > values.length())
    {
        result = Array(Rice::detail::protect(rb_ary_dup, output.value()));
        for (ae_int_t i = 0; i < values.length(); ++i)
        {
            result[i] = values[i];
        }
    }
    else
    {
        result = to_ruby(values);
    }
    Rice::detail::protect(rb_ary_replace, output.value(), result.value());
    return output;
}
}
