#include "bindings.hpp"
#include "support/arrays.hpp"
#include "specialfunctions.h"
#include <array>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;

Array log_gamma(double x)
{
    double sign = 0;
    const double value = alglib::lngamma(x, sign);
    Array result;
    result.push(value);
    result.push(sign);
    return result;
}

template <auto function, typename... Args>
double scalar(Args... args)
{
    return function(args..., alglib::xdefault);
}

template <auto function, std::size_t Count, typename... Args, std::size_t... Indices>
Array collect_outputs(std::index_sequence<Indices...>, Args... inputs)
{
    std::array<double, Count> outputs{};
    function(inputs..., outputs[Indices]..., alglib::xdefault);
    return Array(outputs.begin(), outputs.end());
}

template <auto function, std::size_t Count, typename... Args>
Array multiple_outputs(Args... inputs)
{
    return collect_outputs<function, Count>(std::make_index_sequence<Count>{}, inputs...);
}

void check_degree(ae_int_t degree)
{
    if (degree < 0)
    {
        throw std::invalid_argument("polynomial degree must be non-negative");
    }
}

alglib::real_1d_array series_input(Array values, ae_int_t degree)
{
    check_degree(degree);
    if (degree >= values.size())
    {
        throw std::invalid_argument("a degree-n series requires at least n + 1 coefficients");
    }
    return real_vector(values, degree + 1);
}

template <auto function>
double polynomial_sum(Array values, ae_int_t degree, double x)
{
    return function(series_input(values, degree), degree, x, alglib::xdefault);
}

template <auto function>
Array polynomial_coefficients(ae_int_t degree)
{
    check_degree(degree);
    alglib::real_1d_array result;
    function(degree, result, alglib::xdefault);
    return to_ruby(result);
}

double chebyshev_sum(Array values, ae_int_t kind, ae_int_t degree, double x)
{
    return alglib::chebyshevsum(series_input(values, degree), kind, degree, x);
}

Array from_chebyshev(Array values, ae_int_t degree)
{
    alglib::real_1d_array result;
    alglib::fromchebyshev(series_input(values, degree), degree, result);
    return to_ruby(result);
}
}

void bind_special_functions(Module raw)
{
#include "scalar_bindings.inc"
    raw.define_module_function("lngamma", &log_gamma)
       .define_module_function("airy", &multiple_outputs<alglib::airy, 4, double>)
       .define_module_function("fresnelintegral", &multiple_outputs<alglib::fresnelintegral, 2, double>)
       .define_module_function("sinecosineintegrals", &multiple_outputs<alglib::sinecosineintegrals, 2, double>)
       .define_module_function("hyperbolicsinecosineintegrals",
                               &multiple_outputs<alglib::hyperbolicsinecosineintegrals, 2, double>)
       .define_module_function("jacobianellipticfunctions",
                               &multiple_outputs<alglib::jacobianellipticfunctions, 4, double, double>)
       .define_module_function("laguerresum", &polynomial_sum<alglib::laguerresum>)
       .define_module_function("hermitesum", &polynomial_sum<alglib::hermitesum>)
       .define_module_function("legendresum", &polynomial_sum<alglib::legendresum>)
       .define_module_function("chebyshevsum", &chebyshev_sum)
       .define_module_function("laguerrecoefficients", &polynomial_coefficients<alglib::laguerrecoefficients>)
       .define_module_function("hermitecoefficients", &polynomial_coefficients<alglib::hermitecoefficients>)
       .define_module_function("legendrecoefficients", &polynomial_coefficients<alglib::legendrecoefficients>)
       .define_module_function("chebyshevcoefficients", &polynomial_coefficients<alglib::chebyshevcoefficients>)
       .define_module_function("fromchebyshev", &from_chebyshev);
}

}
