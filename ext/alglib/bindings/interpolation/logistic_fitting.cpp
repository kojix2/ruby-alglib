#include "bindings.hpp"
#include "interpolation.h"
#include "interpolation/inputs.hpp"
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::lsfitreport;
using interpolation_inputs::Length;
using Bound = std::optional<double>;

struct Coefficients
{
    double a = 0;
    double b = 0;
    double c = 0;
    double d = 0;
    double g = 1;
};

double bound_value(Bound value)
{
    return value.value_or(std::numeric_limits<double>::quiet_NaN());
}

Array fit_result(const Coefficients &coefficients, bool include_shape, lsfitreport &report)
{
    Array values;
    values.push(coefficients.a);
    values.push(coefficients.b);
    values.push(coefficients.c);
    values.push(coefficients.d);
    if (include_shape)
    {
        values.push(coefficients.g);
    }
    Array result;
    result.push(values);
    result.push(std::move(report), true);
    return result;
}

double evaluate_four(double x, double a, double b, double c, double d)
{
    return alglib::logisticcalc4(x, a, b, c, d);
}

double evaluate_five(double x, double a, double b, double c, double d, double g)
{
    return alglib::logisticcalc5(x, a, b, c, d, g);
}

Array fit_four(Array x, Array y, Length n)
{
    const auto grid = interpolation_inputs::read_grid(x, y, n);
    Coefficients c;
    lsfitreport report;
    alglib::logisticfit4(grid.x, grid.y, grid.size, c.a, c.b, c.c, c.d, report);
    return fit_result(c, false, report);
}

Array fit_four_constrained(Array x, Array y, Bound left, Bound right, Length n)
{
    const auto grid = interpolation_inputs::read_grid(x, y, n);
    Coefficients c;
    lsfitreport report;
    alglib::logisticfit4ec(grid.x, grid.y, grid.size, bound_value(left), bound_value(right), c.a, c.b, c.c, c.d, report);
    return fit_result(c, false, report);
}

Array fit_five(Array x, Array y, Length n)
{
    const auto grid = interpolation_inputs::read_grid(x, y, n);
    Coefficients c;
    lsfitreport report;
    alglib::logisticfit5(grid.x, grid.y, grid.size, c.a, c.b, c.c, c.d, c.g, report);
    return fit_result(c, true, report);
}

Array fit_five_constrained(Array x, Array y, Bound left, Bound right, Length n)
{
    const auto grid = interpolation_inputs::read_grid(x, y, n);
    Coefficients c;
    lsfitreport report;
    alglib::logisticfit5ec(grid.x, grid.y, grid.size, bound_value(left), bound_value(right), c.a, c.b, c.c, c.d, c.g, report);
    return fit_result(c, true, report);
}

Array fit_extended(Array x, Array y, Bound left, Bound right, bool four, double penalty,
                   double tolerance, ae_int_t restarts, Length n)
{
    const auto grid = interpolation_inputs::read_grid(x, y, n);
    Coefficients c;
    lsfitreport report;
    alglib::logisticfit45x(grid.x, grid.y, grid.size, bound_value(left), bound_value(right), four,
                           penalty, tolerance, restarts, c.a, c.b, c.c, c.d, c.g, report);
    return fit_result(c, true, report);
}
}

void bind_logistic_fitting(Module raw)
{
    const Arg x("x"), y("y"), a("a"), b("b"), c("c"), d("d");
    raw.define_module_function("logisticcalc4", &evaluate_four, x, a, b, c, d)
       .define_module_function("logisticcalc5", &evaluate_five, x, a, b, c, d, Arg("g"))
       .define_module_function("logisticfit4", &fit_four, x, y, Arg("n") = Length{})
       .define_module_function("logisticfit4ec", &fit_four_constrained,
                               x, y, Arg("left") = Bound{}, Arg("right") = Bound{}, Arg("n") = Length{})
       .define_module_function("logisticfit5", &fit_five, x, y, Arg("n") = Length{})
       .define_module_function("logisticfit5ec", &fit_five_constrained,
                               x, y, Arg("left") = Bound{}, Arg("right") = Bound{}, Arg("n") = Length{})
       .define_module_function("logisticfit45x", &fit_extended,
                               x, y, Arg("left") = Bound{}, Arg("right") = Bound{}, Arg("four_parameters") = false,
                               Arg("penalty") = 0.0, Arg("tolerance") = 0.0, Arg("restarts") = ae_int_t{0}, Arg("n") = Length{});
}
}
