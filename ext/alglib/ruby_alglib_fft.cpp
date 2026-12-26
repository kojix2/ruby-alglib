#include "alglib_converters.h"
#include "fasttransforms.h"
#include <limits>
#include <optional>
#include <type_traits>

namespace
{
using alglib::ae_int_t;
using RealVector = alglib::real_1d_array;
using ComplexVector = alglib::complex_1d_array;
using Length = std::optional<ae_int_t>;

template <typename Vector>
Vector read_vector(Array values, ae_int_t length)
{
    if constexpr (std::is_same_v<Vector, RealVector>)
    {
        Array prefix(Rice::detail::protect(rb_ary_subseq, values.value(), 0L, static_cast<long>(length)));
        return ruby_array_to_real_1d_array(prefix);
    }
    else
    {
        return ruby_array_to_complex_1d_array(values, length);
    }
}

Array write_prefix(const RealVector &values, ae_int_t size)
{
    return real_1d_prefix_to_ruby_array(values, size);
}

Array write_prefix(const ComplexVector &values, ae_int_t size)
{
    return complex_1d_prefix_to_ruby_array(values, size);
}

template <typename Vector>
struct TransformBuffer
{
    Vector storage;
    ae_int_t size = 0;

    ae_int_t length() const { return size; }
    ae_int_t capacity() const { return storage.length(); }
    Array to_a() const { return write_prefix(storage, size); }
};

template <typename Vector>
void define_buffer(Module raw, const char *name)
{
    using Buffer = TransformBuffer<Vector>;
    define_class_under<Buffer>(raw, name)
        .define_constructor(Constructor<Buffer>())
        .define_method("length", &Buffer::length)
        .define_method("capacity", &Buffer::capacity)
        .define_method("to_a", &Buffer::to_a);
}

ae_int_t input_length(const Array &values, Length length)
{
    const ae_int_t size = length.value_or(values.size());
    if (size <= 0 || size > values.size())
    {
        throw std::invalid_argument("transform length must be between 1 and the input array size");
    }
    return size;
}

template <typename Vector, void (*transform)(Vector &, ae_int_t, alglib::xparams)>
Array transform_in_place(Array values, Length length)
{
    Rice::detail::protect(rb_check_frozen, values.value());
    const ae_int_t size = input_length(values, length);
    auto input = read_vector<Vector>(values, size);
    transform(input, size, alglib::xdefault);

    // Keep the tail outside the transform, including the original Ruby types.
    const Array transformed = write_prefix(input, size);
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

Array fft_real(Array values, Length length)
{
    const ae_int_t size = input_length(values, length);
    const auto input = read_vector<RealVector>(values, size);
    ComplexVector result;
    alglib::fftr1d(input, result);
    return complex_1d_array_to_ruby_array(result);
}

Array fft_real_inverse(Array spectrum, Length length)
{
    const ae_int_t size = inverse_real_length(spectrum, length);
    const auto input = read_vector<ComplexVector>(spectrum, size / 2 + 1);
    RealVector result;
    alglib::fftr1dinv(input, size, result);
    return real_1d_array_to_ruby_array(result);
}

void fft_real_buffer(Array values, TransformBuffer<ComplexVector> &buffer, Length length)
{
    const ae_int_t size = input_length(values, length);
    const auto input = read_vector<RealVector>(values, size);
    buffer.size = 0;
    alglib::fftr1dbuf(input, buffer.storage);
    buffer.size = size;
}

void fft_real_inverse_buffer(Array spectrum, TransformBuffer<RealVector> &buffer, Length length)
{
    const ae_int_t size = inverse_real_length(spectrum, length);
    const auto input = read_vector<ComplexVector>(spectrum, size / 2 + 1);
    buffer.size = 0;
    alglib::fftr1dinvbuf(input, size, buffer.storage);
    buffer.size = size;
}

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

void init_alglib_fft(Module raw)
{
    define_buffer<RealVector>(raw, "RealTransformBuffer");
    define_buffer<ComplexVector>(raw, "ComplexTransformBuffer");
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
