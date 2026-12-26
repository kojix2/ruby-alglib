#include "bindings.hpp"
#include "fast_transforms/transform_support.hpp"
#include "fasttransforms.h"
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace fast_transforms;

enum class ResultSize { Linear, Circular, InverseLinear };

template <ResultSize shape>
ae_int_t output_length(ae_int_t left, ae_int_t right)
{
    if constexpr (shape == ResultSize::Circular)
    {
        return left;
    }
    else if constexpr (shape == ResultSize::InverseLinear)
    {
        if (right > left)
        {
            throw std::invalid_argument("response length exceeds the convolved signal length");
        }
        return left - right + 1;
    }
    else
    {
        if (left > std::numeric_limits<ae_int_t>::max() - (right - 1))
        {
            throw std::length_error("transform result length exceeds the native integer range");
        }
        return left + (right - 1);
    }
}

template <typename Vector, auto transform, ResultSize shape>
void transform_binary_buffer(Array left, Array right, TransformBuffer<Vector> &buffer,
                             Length left_length, Length right_length)
{
    const ae_int_t left_size = input_length(left, left_length);
    const ae_int_t right_size = input_length(right, right_length);
    const ae_int_t size = output_length<shape>(left_size, right_size);
    const auto a = read_vector<Vector>(left, left_size);
    const auto b = read_vector<Vector>(right, right_size);
    buffer.size = 0;
    transform(a, left_size, b, right_size, buffer.storage, alglib::xdefault);
    check_transform_result(buffer.storage, size);
    buffer.size = size;
}

template <typename Vector, auto transform, ResultSize shape>
Array transform_binary(Array left, Array right, Length left_length, Length right_length)
{
    TransformBuffer<Vector> result;
    transform_binary_buffer<Vector, transform, shape>(left, right, result, left_length, right_length);
    return result.to_a();
}

template <typename Vector, auto buffered, ResultSize shape>
void define_binary(Module raw, const char *name, const char *buffered_name)
{
    raw.define_module_function(name, &transform_binary<Vector, buffered, shape>,
        Arg("left"), Arg("right"), Arg("left_length") = Length{}, Arg("right_length") = Length{});
    raw.define_module_function(buffered_name, &transform_binary_buffer<Vector, buffered, shape>,
        Arg("left"), Arg("right"), Arg("buffer"), Arg("left_length") = Length{}, Arg("right_length") = Length{});
}
}

void bind_convolution_and_correlation(Module raw)
{
    define_binary<RealVector, alglib::convr1dbuf, ResultSize::Linear>(raw, "convr1d", "convr1dbuf");
    define_binary<RealVector, alglib::convr1dinvbuf, ResultSize::InverseLinear>(raw, "convr1dinv", "convr1dinvbuf");
    define_binary<RealVector, alglib::convr1dcircularbuf, ResultSize::Circular>(
        raw, "convr1dcircular", "convr1dcircularbuf");
    define_binary<RealVector, alglib::convr1dcircularinvbuf, ResultSize::Circular>(
        raw, "convr1dcircularinv", "convr1dcircularinvbuf");
    define_binary<RealVector, alglib::corrr1dbuf, ResultSize::Linear>(raw, "corrr1d", "corrr1dbuf");
    define_binary<RealVector, alglib::corrr1dcircularbuf, ResultSize::Circular>(
        raw, "corrr1dcircular", "corrr1dcircularbuf");

    define_binary<ComplexVector, alglib::convc1dbuf, ResultSize::Linear>(raw, "convc1d", "convc1dbuf");
    define_binary<ComplexVector, alglib::convc1dinvbuf, ResultSize::InverseLinear>(raw, "convc1dinv", "convc1dinvbuf");
    define_binary<ComplexVector, alglib::convc1dcircularbuf, ResultSize::Circular>(
        raw, "convc1dcircular", "convc1dcircularbuf");
    define_binary<ComplexVector, alglib::convc1dcircularinvbuf, ResultSize::Circular>(
        raw, "convc1dcircularinv", "convc1dcircularinvbuf");
    define_binary<ComplexVector, alglib::corrc1dbuf, ResultSize::Linear>(raw, "corrc1d", "corrc1dbuf");
    define_binary<ComplexVector, alglib::corrc1dcircularbuf, ResultSize::Circular>(
        raw, "corrc1dcircular", "corrc1dcircularbuf");
}
}
