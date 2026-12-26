#include "alglib_alglibmisc.h"
#include <optional>

namespace
{
using alglib::ae_int_t;
using alglib::hqrndstate;

hqrndstate randomize()
{
    hqrndstate state;
    alglib::hqrndrandomize(state);
    return state;
}

hqrndstate seed(ae_int_t first, ae_int_t second)
{
    hqrndstate state;
    alglib::hqrndseed(first, second, state);
    return state;
}

template <auto sample, typename... Args>
auto scalar(hqrndstate &state, Args... args)
{
    return sample(state, args..., alglib::xdefault);
}

template <auto sample>
Array pair(hqrndstate &state)
{
    double first;
    double second;
    sample(state, first, second, alglib::xdefault);
    Array result(2L);
    result.push(first);
    result.push(second);
    return result;
}

Array normal_vector(hqrndstate &state, ae_int_t count)
{
    alglib::real_1d_array result;
    alglib::hqrndnormalv(state, count, result);
    return real_1d_array_to_ruby_array(result);
}

Array normal_matrix(hqrndstate &state, ae_int_t rows, ae_int_t columns)
{
    alglib::real_2d_array result;
    alglib::hqrndnormalm(state, rows, columns, result);
    return real_2d_array_to_ruby_array(result);
}

template <auto sample>
double sample_distribution(hqrndstate &state, Array values, std::optional<ae_int_t> length)
{
    const ae_int_t count = length.value_or(values.size());
    if (count <= 0 || count > values.size())
    {
        throw std::invalid_argument("sample size must be between 1 and the input array size");
    }
    Array prefix(Rice::detail::protect(rb_ary_subseq, values.value(), 0L, static_cast<long>(count)));
    auto input = ruby_array_to_real_1d_array(prefix);
    return sample(state, input, count, alglib::xdefault);
}
}

double rb_hqrndnormal()
{
    auto state = randomize();
    return alglib::hqrndnormal(state);
}

Array rb_hqrndnormalv(alglib::ae_int_t n)
{
    auto state = randomize();
    return normal_vector(state, n);
}

void init_alglib_random(Module raw)
{
    define_class_under<hqrndstate>(raw, "HQRndState");
    raw.define_module_function("hqrndrandomize", &randomize)
       .define_module_function("hqrndseed", &seed)
       .define_module_function("hqrnduniformr", &scalar<alglib::hqrnduniformr>)
       .define_module_function("hqrnduniformi", &scalar<alglib::hqrnduniformi, ae_int_t>)
       .define_module_function("hqrndnormal", &scalar<alglib::hqrndnormal>)
       .define_module_function("hqrndnormalv", &normal_vector)
       .define_module_function("hqrndnormalm", &normal_matrix)
       .define_module_function("hqrndunit2", &pair<alglib::hqrndunit2>)
       .define_module_function("hqrndnormal2", &pair<alglib::hqrndnormal2>)
       .define_module_function("hqrndexponential", &scalar<alglib::hqrndexponential, double>)
       .define_module_function("hqrnddiscrete", &sample_distribution<alglib::hqrnddiscrete>,
                               Arg("state"), Arg("values"), Arg("n") = std::optional<ae_int_t>{})
       .define_module_function("hqrndcontinuous", &sample_distribution<alglib::hqrndcontinuous>,
                               Arg("state"), Arg("values"), Arg("n") = std::optional<ae_int_t>{});
}
