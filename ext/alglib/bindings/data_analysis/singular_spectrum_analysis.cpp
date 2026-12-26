#include "bindings.hpp"
#include "dataanalysis.h"
#include "support/arrays.hpp"
#include "support/default_parameters.hpp"
#include <cmath>
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::real_2d_array;
using alglib::ssamodel;
using Length = std::optional<ae_int_t>;

constexpr auto element_limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));

void check_window(ae_int_t width)
{
    if (width > 0 && width > element_limit / width)
    {
        throw std::range_error("SSA window exceeds native storage");
    }
}

void set_window(ssamodel &model, ae_int_t width)
{
    check_window(width);
    alglib::ssasetwindow(model, width);
}

void set_basis(ssamodel &model, Array basis, Length window, Length components)
{
    if (window)
    {
        check_window(*window);
    }
    const auto values = real_matrix(basis, window, components);
    check_window(values.rows());
    alglib::ssasetalgoprecomputed(model, values, values.rows(), values.cols());
}

void check_update(double iterations)
{
    if (!(std::isfinite(iterations) && iterations >= 0 &&
          static_cast<long double>(iterations) < static_cast<long double>(std::numeric_limits<ae_int_t>::max() - 1)))
    {
        throw std::invalid_argument("SSA update iterations must be finite, nonnegative and in the native range");
    }
}

real_1d_array read_sequence(Array data, Length n)
{
    return real_vector(data, n.value_or(data.size()));
}

void add_sequence(ssamodel &model, Array data, Length n)
{
    const auto input = read_sequence(data, n);
    alglib::ssaaddsequence(model, input, input.length());
}

void append_point(ssamodel &model, double value, double iterations)
{
    check_update(iterations);
    alglib::ssaappendpointandupdate(model, value, iterations);
}

void append_sequence(ssamodel &model, Array data, double iterations, Length n)
{
    check_update(iterations);
    const auto input = read_sequence(data, n);
    alglib::ssaappendsequenceandupdate(model, input, input.length(), iterations);
}

Array basis(ssamodel &model)
{
    real_2d_array values;
    real_1d_array singular_values;
    ae_int_t width, components;
    alglib::ssagetbasis(model, values, singular_values, width, components);
    Array result;
    result.push(to_ruby(values));
    result.push(to_ruby(singular_values));
    result.push(width);
    result.push(components);
    return result;
}

Array recurrence(ssamodel &model)
{
    real_1d_array coefficients;
    ae_int_t width;
    alglib::ssagetlrr(model, coefficients, width);
    Array result;
    result.push(to_ruby(coefficients));
    result.push(width);
    return result;
}

Array analyze_window(ssamodel &model)
{
    real_1d_array trend, noise;
    ae_int_t width;
    alglib::ssaanalyzelastwindow(model, trend, noise, width);
    Array result;
    result.push(to_ruby(trend));
    result.push(to_ruby(noise));
    result.push(width);
    return result;
}

Array analyze_last(ssamodel &model, ae_int_t n)
{
    if (n > element_limit)
    {
        throw std::range_error("SSA analysis length exceeds native storage");
    }
    real_1d_array trend, noise;
    alglib::ssaanalyzelast(model, n, trend, noise);
    Array result;
    result.push(to_ruby(trend));
    result.push(to_ruby(noise));
    return result;
}

Array analyze_sequence(ssamodel &model, Array data, Length n)
{
    const auto input = read_sequence(data, n);
    real_1d_array trend, noise;
    alglib::ssaanalyzesequence(model, input, input.length(), trend, noise);
    Array result;
    result.push(to_ruby(trend));
    result.push(to_ruby(noise));
    return result;
}

template <auto forecast, typename... Arguments>
Array forecast_last(ssamodel &model, ae_int_t ticks, Arguments... args)
{
    if (ticks > element_limit - model.c_ptr()->windowwidth)
    {
        throw std::range_error("SSA forecast length exceeds native storage");
    }
    real_1d_array trend;
    forecast(model, args..., ticks, trend, alglib::xdefault);
    return to_ruby(trend);
}

template <auto forecast, typename... Arguments>
Array forecast_sequence(ssamodel &model, Array data, ae_int_t ticks, bool smooth, Length n, Arguments... args)
{
    if (ticks > element_limit - model.c_ptr()->windowwidth)
    {
        throw std::range_error("SSA forecast length exceeds native storage");
    }
    const auto input = read_sequence(data, n);
    real_1d_array trend;
    forecast(model, input, input.length(), args..., ticks, smooth, trend, alglib::xdefault);
    return to_ruby(trend);
}

using SequenceForecast = void (*)(ssamodel &, const real_1d_array &, ae_int_t, ae_int_t, bool,
                                  real_1d_array &, alglib::xparams);
using AverageForecast = void (*)(ssamodel &, const real_1d_array &, ae_int_t, ae_int_t, ae_int_t, bool,
                                 real_1d_array &, alglib::xparams);
}

void bind_singular_spectrum_analysis(Module raw)
{
    define_class_under<ssamodel>(raw, "SSAModel");
    const Arg model("model"), data("sequence"), ticks("forecast_length"), windows("windows"), iterations("update_iterations");
    raw.define_module_function("ssacreate", [] {
           ssamodel state;
           alglib::ssacreate(state);
           return state;
       })
       .define_module_function("ssasetwindow", &set_window, model, Arg("width"))
       .define_module_function("ssasetseed", with_default_parameters<alglib::ssasetseed>(), model, Arg("seed"))
       .define_module_function("ssasetpoweruplength", with_default_parameters<alglib::ssasetpoweruplength>(), model, Arg("length"))
       .define_module_function("ssasetmemorylimit", with_default_parameters<alglib::ssasetmemorylimit>(), model, Arg("limit"))
       .define_module_function("ssaaddsequence", &add_sequence, model, data, Arg("n") = Length{})
       .define_module_function("ssaappendpointandupdate", &append_point, model, Arg("value"), iterations)
       .define_module_function("ssaappendsequenceandupdate", &append_sequence, model, data, iterations, Arg("n") = Length{})
       .define_module_function("ssasetalgoprecomputed", &set_basis, model, Arg("basis"),
                               Arg("width") = Length{}, Arg("components") = Length{})
       .define_module_function("ssasetalgotopkdirect", with_default_parameters<alglib::ssasetalgotopkdirect>(), model, Arg("k"))
       .define_module_function("ssasetalgotopkrealtime", with_default_parameters<alglib::ssasetalgotopkrealtime>(), model, Arg("k"))
       .define_module_function("ssacleardata", with_default_parameters<alglib::ssacleardata>(), model)
       .define_module_function("ssagetbasis", &basis, model)
       .define_module_function("ssagetlrr", &recurrence, model)
       .define_module_function("ssaanalyzelastwindow", &analyze_window, model)
       .define_module_function("ssaanalyzelast", &analyze_last, model, Arg("n"))
       .define_module_function("ssaanalyzesequence", &analyze_sequence, model, data, Arg("n") = Length{})
       .define_module_function("ssaforecastlast", &forecast_last<alglib::ssaforecastlast>, model, ticks)
       .define_module_function("ssaforecastsequence", &forecast_sequence<static_cast<SequenceForecast>(alglib::ssaforecastsequence)>,
                               model, data, ticks, Arg("smooth") = true, Arg("n") = Length{})
       .define_module_function("ssaforecastavglast", &forecast_last<alglib::ssaforecastavglast, ae_int_t>, model, ticks, windows)
       .define_module_function("ssaforecastavgsequence", [](ssamodel &state, Array values, ae_int_t n_predictions,
                                                          ae_int_t count, bool smooth, Length n) {
           return forecast_sequence<static_cast<AverageForecast>(alglib::ssaforecastavgsequence)>(
               state, values, n_predictions, smooth, n, count);
       }, model, data, ticks, windows, Arg("smooth") = true, Arg("n") = Length{});
}
}
