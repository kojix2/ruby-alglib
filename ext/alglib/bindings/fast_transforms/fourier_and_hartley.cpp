#include "bindings.hpp"
#include "support/array_input.hpp"
#include "fast_transforms/transform_support.hpp"
#include "fasttransforms.h"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace fast_transforms;

template <typename Vector, void (*transform)(Vector &, ae_int_t, alglib::xparams)>
Array transform_in_place(Array values, Length length)
{
    Rice::detail::protect(rb_check_frozen, values.value());
    const ae_int_t size = input_length(values, length);
    auto input = read_vector<Vector>(values, size);
    transform(input, size, alglib::xdefault);
    check_transform_result(input, size);

    // Keep the tail outside the transform, including the original Ruby types.
    const Array transformed = to_ruby(input, size);
    Array result(Rice::detail::protect(rb_ary_dup, values.value()));
    for (ae_int_t index = 0; index < size; ++index)
    {
        result[index] = transformed[index];
    }
    Rice::detail::protect(rb_ary_replace, values.value(), result.value());
    return values;
}

ae_int_t inverse_real_length(const Array &spectrum, Length length)
{
    const ae_int_t size = length.value_or(spectrum.size());
    if (size <= 0 || spectrum.size() < size / 2 + 1)
    {
        throw std::invalid_argument("real inverse FFT requires a positive length and at least floor(n / 2) + 1 frequencies");
    }
    return size;
}

Array fft_real(Object values, Length length)
{
    const auto input = input_vector(values, length);
    const auto size = input.length();
    if (size <= 0)
    {
        throw std::invalid_argument("transform length must be between 1 and the input array size");
    }
    ComplexVector result;
    alglib::fftr1d(input, result);
    check_transform_result(result, size);
    return to_ruby(result);
}

Array fft_real_inverse(Array spectrum, Length length)
{
    const ae_int_t size = inverse_real_length(spectrum, length);
    const auto input = read_vector<ComplexVector>(spectrum, size / 2 + 1);
    RealVector result;
    alglib::fftr1dinv(input, size, result);
    check_transform_result(result, size);
    return to_ruby(result);
}

void fft_real_buffer(Array values, TransformBuffer<ComplexVector> &buffer, Length length)
{
    const ae_int_t size = input_length(values, length);
    const auto input = read_vector<RealVector>(values, size);
    buffer.size = 0;
    alglib::fftr1dbuf(input, buffer.storage);
    check_transform_result(buffer.storage, size);
    buffer.size = size;
}

void fft_real_inverse_buffer(Array spectrum, TransformBuffer<RealVector> &buffer, Length length)
{
    const ae_int_t size = inverse_real_length(spectrum, length);
    const auto input = read_vector<ComplexVector>(spectrum, size / 2 + 1);
    buffer.size = 0;
    alglib::fftr1dinvbuf(input, size, buffer.storage);
    check_transform_result(buffer.storage, size);
    buffer.size = size;
}
}

void bind_fourier_and_hartley(Module raw)
{
    raw.define_module_function("fftc1d", &transform_in_place<ComplexVector, alglib::fftc1d>,
                               Arg("values"), Arg("n") = Length{})
       .define_module_function("fftc1dinv", &transform_in_place<ComplexVector, alglib::fftc1dinv>,
                               Arg("values"), Arg("n") = Length{})
       .define_module_function("fftr1d", &fft_real, Arg("values"), Arg("n") = Length{})
       .define_module_function("fftr1dinv", &fft_real_inverse, Arg("spectrum"), Arg("n") = Length{})
       .define_module_function("fftr1dbuf", &fft_real_buffer, Arg("values"), Arg("buffer"), Arg("n") = Length{})
       .define_module_function("fftr1dinvbuf", &fft_real_inverse_buffer,
                               Arg("spectrum"), Arg("buffer"), Arg("n") = Length{})
       .define_module_function("fhtr1d", &transform_in_place<RealVector, alglib::fhtr1d>,
                               Arg("values"), Arg("n") = Length{})
       .define_module_function("fhtr1dinv", &transform_in_place<RealVector, alglib::fhtr1dinv>,
                               Arg("values"), Arg("n") = Length{});
}
}
