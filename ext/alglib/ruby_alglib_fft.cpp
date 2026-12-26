#include "alglib_converters.h"
#include "fasttransforms.h"
#include <optional>

namespace
{
using alglib::ae_int_t;
using Length = std::optional<ae_int_t>;
using ComplexTransform = void (*)(alglib::complex_1d_array &, ae_int_t, alglib::xparams);

ae_int_t input_length(const Array &values, Length length)
{
    const ae_int_t count = length.value_or(values.size());
    if (count <= 0 || count > values.size())
    {
        throw std::invalid_argument("FFT length must be between 1 and the input array size");
    }
    return count;
}

template <ComplexTransform transform>
Array fft_complex(Array values, Length length)
{
    Rice::detail::protect(rb_check_frozen, values.value());
    const ae_int_t count = input_length(values, length);
    auto input = ruby_array_to_complex_1d_array(values, count);
    transform(input, count, alglib::xdefault);

    // Keep the tail outside the transform, including the original Ruby types.
    const Array spectrum = complex_1d_array_to_ruby_array(input);
    Array result(Rice::detail::protect(rb_ary_dup, values.value()));
    for (ae_int_t index = 0; index < count; ++index)
    {
        result[index] = spectrum[index];
    }
    Rice::detail::protect(rb_ary_replace, values.value(), result.value());
    return values;
}

Array fft_real(Array values, Length length)
{
    const ae_int_t count = input_length(values, length);
    Array prefix(Rice::detail::protect(rb_ary_subseq, values.value(), 0L, static_cast<long>(count)));
    auto input = ruby_array_to_real_1d_array(prefix);
    alglib::complex_1d_array result;
    alglib::fftr1d(input, result);
    return complex_1d_array_to_ruby_array(result);
}

Array fft_real_inverse(Array spectrum, Length length)
{
    const ae_int_t count = length.value_or(spectrum.size());
    if (count <= 0 || spectrum.size() < count / 2 + 1)
    {
        throw std::invalid_argument("real inverse FFT requires a positive length and at least floor(n / 2) + 1 frequencies");
    }
    auto input = ruby_array_to_complex_1d_array(spectrum, count / 2 + 1);
    alglib::real_1d_array result;
    alglib::fftr1dinv(input, count, result);
    return real_1d_array_to_ruby_array(result);
}
}

void init_alglib_fft(Module raw)
{
    raw.define_module_function("fftc1d", &fft_complex<alglib::fftc1d>, Arg("values"), Arg("n") = Length{})
       .define_module_function("fftc1dinv", &fft_complex<alglib::fftc1dinv>, Arg("values"), Arg("n") = Length{})
       .define_module_function("fftr1d", &fft_real, Arg("values"), Arg("n") = Length{})
       .define_module_function("fftr1dinv", &fft_real_inverse, Arg("spectrum"), Arg("n") = Length{});
}
