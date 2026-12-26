#include "bindings.hpp"
#include "support/arrays.hpp"
#include "alglibmisc.h"
#include <complex>
#include <limits>
#include <type_traits>
#include <utility>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::boolean_1d_array;
using alglib::boolean_2d_array;
using alglib::complex_1d_array;
using alglib::complex_2d_array;
using alglib::integer_1d_array;
using alglib::integer_2d_array;
using alglib::real_1d_array;
using alglib::real_2d_array;
using alglib::xdebugrecord1;

template <typename Native>
Native read(const Array &input)
{
    if constexpr (std::is_same_v<Native, boolean_1d_array>) return boolean_vector(input, input.size());
    if constexpr (std::is_same_v<Native, integer_1d_array>) return integer_vector(input, input.size());
    if constexpr (std::is_same_v<Native, real_1d_array>) return real_vector(input);
    if constexpr (std::is_same_v<Native, complex_1d_array>) return complex_vector(input, input.size());
    if constexpr (std::is_same_v<Native, boolean_2d_array>) return boolean_matrix(input);
    if constexpr (std::is_same_v<Native, integer_2d_array>) return integer_matrix(input);
    if constexpr (std::is_same_v<Native, real_2d_array>) return real_matrix(input);
    if constexpr (std::is_same_v<Native, complex_2d_array>) return complex_matrix(input);
}

template <typename Native, typename Visitor>
void visit_integers(const Native &input, Visitor visit)
{
    if constexpr (std::is_same_v<Native, integer_1d_array>)
    {
        for (ae_int_t i = 0; i < input.length(); ++i)
        {
            visit(input[i]);
        }
    }
    else if constexpr (std::is_same_v<Native, integer_2d_array>)
    {
        for (ae_int_t i = 0; i < input.rows(); ++i)
        {
            for (ae_int_t j = 0; j < input.cols(); ++j)
            {
                visit(input[i][j]);
            }
        }
    }
}

template <typename Native, auto function>
auto statistic(Array input)
{
    const auto values = read<Native>(input);
    ae_int_t total = 0;
    visit_integers(values, [&](ae_int_t value) {
        if ((value > 0 && total > std::numeric_limits<ae_int_t>::max() - value) ||
            (value < 0 && total < std::numeric_limits<ae_int_t>::min() - value))
        {
            throw std::range_error("sum exceeds the native integer range");
        }
        total += value;
    });
    const auto result = function(values, alglib::xdefault);
    if constexpr (std::is_same_v<decltype(result), const alglib::complex>)
    {
        return std::complex<double>{result.x, result.y};
    }
    else
    {
        return result;
    }
}

template <typename Native, auto function, bool negates = false>
Array alter(Array input)
{
    Rice::detail::protect(rb_check_frozen, input.value());
    auto values = read<Native>(input);
    if constexpr (negates)
    {
        visit_integers(values, [](ae_int_t value) {
            if (value == std::numeric_limits<ae_int_t>::min())
            {
                throw std::range_error("negation exceeds the native integer range");
            }
        });
    }
    function(values, alglib::xdefault);
    const Array output = to_ruby(values);
    Rice::detail::protect(rb_ary_replace, input.value(), output.value());
    return input;
}

template <typename Native, auto function>
Array generate_vector(ae_int_t size)
{
    if (size < 0)
    {
        throw std::invalid_argument("array length must be nonnegative");
    }
    using Element = std::remove_reference_t<decltype(std::declval<const Native &>()[0])>;
    constexpr auto limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(Element));
    if (size > limit)
    {
        throw std::range_error("debug array exceeds native storage");
    }
    Native output;
    function(size, output, alglib::xdefault);
    return to_ruby(output);
}

template <typename Native, auto function>
Array generate_matrix(ae_int_t rows, ae_int_t columns)
{
    constexpr auto limit = std::numeric_limits<ae_int_t>::max();
    if (rows < 0 || columns < 0 || columns > limit / 5 || rows > (limit - 5 * columns) / 3)
    {
        throw std::invalid_argument("invalid debug matrix dimensions");
    }
    using Element = std::remove_reference_t<decltype(std::declval<const Native &>()[0][0])>;
    constexpr auto bytes = static_cast<ae_int_t>(sizeof(Element));
    constexpr ae_int_t padding = 63; // ALGLIB 4.08.0 aligns matrix rows to 64 bytes.
    constexpr ae_int_t row_overhead = sizeof(void *) + padding;
    if (columns > (limit - row_overhead) / bytes || rows > (limit - padding) / (columns * bytes + row_overhead))
    {
        throw std::range_error("debug matrix exceeds native storage");
    }
    Native output;
    function(rows, columns, output, alglib::xdefault);
    return to_ruby(output);
}

double masked_product(ae_int_t m, ae_int_t n, Array a, Array b, Array mask)
{
    const auto left = real_matrix(a, m, n);
    const auto right = real_matrix(b, m, n);
    const auto active = boolean_matrix(mask, m, n);
    return alglib::xdebugmaskedbiasedproductsum(m, n, left, right, active);
}

xdebugrecord1 initialize_record()
{
    xdebugrecord1 record;
    alglib::xdebuginitrecord1(record);
    return record;
}

void update_record(xdebugrecord1 &record)
{
    if (record.a.length() == 0)
    {
        throw std::invalid_argument("debug record update needs at least one array element");
    }
    if (record.i == std::numeric_limits<ae_int_t>::max())
    {
        throw std::range_error("record counter exceeds the native integer range");
    }
    alglib::xdebugupdaterecord1(record);
}
}

void bind_xdebug(Module raw)
{
    define_class_under<xdebugrecord1>(raw, "XDebugRecord1")
        .define_method("i", [](const xdebugrecord1 &record) { return record.i; })
        .define_method("i=", [](xdebugrecord1 &record, ae_int_t value) { record.i = value; })
        .define_method("c", [](const xdebugrecord1 &record) { return std::complex<double>{record.c.x, record.c.y}; })
        .define_method("c=", [](xdebugrecord1 &record, Object value) {
            Array values;
            values.push(value);
            record.c = complex_vector(values, 1)[0];
        })
        .define_method("a", [](const xdebugrecord1 &record) { return to_ruby(record.a); })
        .define_method("a=", [](xdebugrecord1 &record, Array input) {
            auto replacement = real_vector(input);
            // The C++ array member is a proxy whose assignment cannot change its size.
            alglib_impl::ae_swap_vectors(record.a.c_ptr(), replacement.c_ptr());
        });

    const Arg a("array"), m("rows"), n("columns"), size("length");
    raw.define_module_function("xdebuginitrecord1", &initialize_record)
       .define_module_function("xdebugupdaterecord1", &update_record, Arg("record"))
       .define_module_function("xdebugb1count", &statistic<boolean_1d_array, alglib::xdebugb1count>, a)
       .define_module_function("xdebugb1not", &alter<boolean_1d_array, alglib::xdebugb1not>, a)
       .define_module_function("xdebugb1appendcopy", &alter<boolean_1d_array, alglib::xdebugb1appendcopy>, a)
       .define_module_function("xdebugb1outeven", &generate_vector<boolean_1d_array, alglib::xdebugb1outeven>, size)
       .define_module_function("xdebugi1sum", &statistic<integer_1d_array, alglib::xdebugi1sum>, a)
       .define_module_function("xdebugi1neg", &alter<integer_1d_array, alglib::xdebugi1neg, true>, a)
       .define_module_function("xdebugi1appendcopy", &alter<integer_1d_array, alglib::xdebugi1appendcopy>, a)
       .define_module_function("xdebugi1outeven", &generate_vector<integer_1d_array, alglib::xdebugi1outeven>, size)
       .define_module_function("xdebugr1sum", &statistic<real_1d_array, alglib::xdebugr1sum>, a)
       .define_module_function("xdebugr1internalcopyandsum", &statistic<real_1d_array, alglib::xdebugr1internalcopyandsum>, a)
       .define_module_function("xdebugr1neg", &alter<real_1d_array, alglib::xdebugr1neg>, a)
       .define_module_function("xdebugr1appendcopy", &alter<real_1d_array, alglib::xdebugr1appendcopy>, a)
       .define_module_function("xdebugr1outeven", &generate_vector<real_1d_array, alglib::xdebugr1outeven>, size)
       .define_module_function("xdebugc1sum", &statistic<complex_1d_array, alglib::xdebugc1sum>, a)
       .define_module_function("xdebugc1neg", &alter<complex_1d_array, alglib::xdebugc1neg>, a)
       .define_module_function("xdebugc1appendcopy", &alter<complex_1d_array, alglib::xdebugc1appendcopy>, a)
       .define_module_function("xdebugc1outeven", &generate_vector<complex_1d_array, alglib::xdebugc1outeven>, size)
       .define_module_function("xdebugb2count", &statistic<boolean_2d_array, alglib::xdebugb2count>, a)
       .define_module_function("xdebugb2not", &alter<boolean_2d_array, alglib::xdebugb2not>, a)
       .define_module_function("xdebugb2transpose", &alter<boolean_2d_array, alglib::xdebugb2transpose>, a)
       .define_module_function("xdebugb2outsin", &generate_matrix<boolean_2d_array, alglib::xdebugb2outsin>, m, n)
       .define_module_function("xdebugi2sum", &statistic<integer_2d_array, alglib::xdebugi2sum>, a)
       .define_module_function("xdebugi2neg", &alter<integer_2d_array, alglib::xdebugi2neg, true>, a)
       .define_module_function("xdebugi2transpose", &alter<integer_2d_array, alglib::xdebugi2transpose>, a)
       .define_module_function("xdebugi2outsin", &generate_matrix<integer_2d_array, alglib::xdebugi2outsin>, m, n)
       .define_module_function("xdebugr2sum", &statistic<real_2d_array, alglib::xdebugr2sum>, a)
       .define_module_function("xdebugr2internalcopyandsum", &statistic<real_2d_array, alglib::xdebugr2internalcopyandsum>, a)
       .define_module_function("xdebugr2neg", &alter<real_2d_array, alglib::xdebugr2neg>, a)
       .define_module_function("xdebugr2transpose", &alter<real_2d_array, alglib::xdebugr2transpose>, a)
       .define_module_function("xdebugr2outsin", &generate_matrix<real_2d_array, alglib::xdebugr2outsin>, m, n)
       .define_module_function("xdebugc2sum", &statistic<complex_2d_array, alglib::xdebugc2sum>, a)
       .define_module_function("xdebugc2neg", &alter<complex_2d_array, alglib::xdebugc2neg>, a)
       .define_module_function("xdebugc2transpose", &alter<complex_2d_array, alglib::xdebugc2transpose>, a)
       .define_module_function("xdebugc2outsincos", &generate_matrix<complex_2d_array, alglib::xdebugc2outsincos>, m, n)
       .define_module_function("xdebugmaskedbiasedproductsum", &masked_product, m, n, Arg("a"), Arg("b"), Arg("mask"));
}
}
