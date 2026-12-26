#include "interpolation.h"
#include "ruby_alglib_interpolation_inputs.h"
#include <utility>

namespace
{
using alglib::ae_int_t;
using alglib::barycentricfitreport;
using alglib::barycentricinterpolant;
using alglib::polynomialfitreport;
using alglib::real_1d_array;
using interpolation_inputs::Length;
using interpolation_inputs::read_constraint_orders;
using interpolation_inputs::read_grid;
using interpolation_inputs::read_weights;

struct Interpolant
{
    barycentricinterpolant native;
    bool initialized = false;

    const barycentricinterpolant &value() const
    {
        check_initialized();
        return native;
    }

    void check_initialized() const
    {
        if (!initialized)
        {
            throw std::runtime_error("the barycentric interpolant has not been built");
        }
    }
};

double evaluate(const Interpolant &model, double x)
{
    return alglib::barycentriccalc(model.value(), x);
}

Array differentiate(const Interpolant &model, double x)
{
    double value, derivative;
    alglib::barycentricdiff1(model.value(), x, value, derivative);
    Array result;
    result.push(value);
    result.push(derivative);
    return result;
}

Array differentiate_twice(const Interpolant &model, double x)
{
    double value, first, second;
    alglib::barycentricdiff2(model.value(), x, value, first, second);
    Array result;
    result.push(value);
    result.push(first);
    result.push(second);
    return result;
}

void transform_x(Interpolant &model, double a, double b)
{
    model.check_initialized();
    alglib::barycentriclintransx(model.native, a, b);
}

void transform_y(Interpolant &model, double a, double b)
{
    model.check_initialized();
    alglib::barycentriclintransy(model.native, a, b);
}

Array unpack(const Interpolant &model)
{
    ae_int_t size = 0;
    real_1d_array x, y, weights;
    alglib::barycentricunpack(model.value(), size, x, y, weights);
    Array result;
    result.push(real_1d_array_to_ruby_array(x));
    result.push(real_1d_array_to_ruby_array(y));
    result.push(real_1d_array_to_ruby_array(weights));
    return result;
}

Interpolant build_xyw(Array x, Array y, Array weights, Length n)
{
    const auto grid = read_grid(x, y, n);
    const auto w = read_weights(weights, grid, n);
    Interpolant result;
    alglib::barycentricbuildxyw(grid.x, grid.y, w, grid.size, result.native);
    result.initialized = true;
    return result;
}

Interpolant build_floater_hormann(Array x, Array y, ae_int_t order, Length n)
{
    const auto grid = read_grid(x, y, n);
    Interpolant result;
    alglib::barycentricbuildfloaterhormann(grid.x, grid.y, grid.size, order, result.native);
    result.initialized = true;
    return result;
}

Interpolant build_polynomial(Array x, Array y, Length n)
{
    const auto grid = read_grid(x, y, n);
    Interpolant result;
    alglib::polynomialbuild(grid.x, grid.y, grid.size, result.native);
    result.initialized = true;
    return result;
}

using BuildGrid = void (*)(double, double, const real_1d_array &, ae_int_t,
                           barycentricinterpolant &, alglib::xparams);
using EvalGrid = double (*)(double, double, const real_1d_array &, ae_int_t, double, alglib::xparams);

template <BuildGrid build>
Interpolant build_regular_grid(double a, double b, Array values, Length n)
{
    const auto y = ruby_array_prefix_to_real_1d_array(values, n.value_or(values.size()));
    Interpolant result;
    build(a, b, y, y.length(), result.native, alglib::xdefault);
    result.initialized = true;
    return result;
}

template <EvalGrid calculate>
double evaluate_regular_grid(double a, double b, Array values, double t, Length n)
{
    const auto y = ruby_array_prefix_to_real_1d_array(values, n.value_or(values.size()));
    return calculate(a, b, y, y.length(), t, alglib::xdefault);
}

template <void (*convert)(const real_1d_array &, ae_int_t, double, double,
                           barycentricinterpolant &, alglib::xparams)>
Interpolant from_coefficients(Array coefficients, double a, double b, Length n)
{
    const auto values = ruby_array_prefix_to_real_1d_array(coefficients, n.value_or(coefficients.size()));
    Interpolant result;
    convert(values, values.length(), a, b, result.native, alglib::xdefault);
    result.initialized = true;
    return result;
}

template <void (*convert)(const barycentricinterpolant &, double, double,
                           real_1d_array &, alglib::xparams)>
Array to_coefficients(const Interpolant &model, double a, double b)
{
    real_1d_array coefficients;
    convert(model.value(), a, b, coefficients, alglib::xdefault);
    return real_1d_array_to_ruby_array(coefficients);
}

template <typename Report>
Array fit_result(Interpolant &model, Report &report)
{
    model.initialized = report.terminationtype > 0;
    Array result;
    result.push(std::move(model), true);
    result.push(std::move(report), true);
    return result;
}

template <typename Report, void (*fit)(const real_1d_array &, const real_1d_array &,
                                       ae_int_t, ae_int_t, barycentricinterpolant &, Report &, alglib::xparams)>
Array fit_standard(Array x, Array y, ae_int_t basis, Length n)
{
    const auto grid = read_grid(x, y, n);
    Interpolant model;
    Report report;
    fit(grid.x, grid.y, grid.size, basis, model.native, report, alglib::xdefault);
    return fit_result(model, report);
}

template <typename Report, void (*fit)(const real_1d_array &, const real_1d_array &, const real_1d_array &,
                                       ae_int_t, const real_1d_array &, const real_1d_array &,
                                       const alglib::integer_1d_array &, ae_int_t, ae_int_t,
                                       barycentricinterpolant &, Report &, alglib::xparams)>
Array fit_constrained(Array x, Array y, Array w, Array xc, Array yc, Array dc, ae_int_t basis, Length n, Length k)
{
    const auto grid = read_grid(x, y, n);
    const auto weights = read_weights(w, grid, n);
    const auto constraints = read_grid(xc, yc, k);
    const auto orders = read_constraint_orders(dc, constraints, k);
    Interpolant model;
    Report report;
    fit(grid.x, grid.y, weights, grid.size, constraints.x, constraints.y, orders, constraints.size,
        basis, model.native, report, alglib::xdefault);
    return fit_result(model, report);
}
}

void init_alglib_polynomial(Module raw)
{
    define_class_under<Interpolant>(raw, "BarycentricInterpolant").define_method("call", &evaluate);
    interpolation_inputs::define_fit_report<polynomialfitreport>(raw, "PolynomialFitReport");
    interpolation_inputs::define_fit_report<barycentricfitreport>(raw, "BarycentricFitReport")
        .define_method("dbest", [](const barycentricfitreport &rep) { return rep.dbest; });

    const auto n = Arg("n") = Length{};
    const auto k = Arg("k") = Length{};
    raw.define_module_function("barycentriccalc", &evaluate)
       .define_module_function("barycentricdiff1", &differentiate)
       .define_module_function("barycentricdiff2", &differentiate_twice)
       .define_module_function("barycentriclintransx", &transform_x)
       .define_module_function("barycentriclintransy", &transform_y)
       .define_module_function("barycentricunpack", &unpack)
       .define_module_function("barycentricbuildxyw", &build_xyw, Arg("x"), Arg("y"), Arg("weights"), n)
       .define_module_function("barycentricbuildfloaterhormann", &build_floater_hormann,
                               Arg("x"), Arg("y"), Arg("order"), n)
       .define_module_function("polynomialbuild", &build_polynomial, Arg("x"), Arg("y"), n)
       .define_module_function("polynomialbuildeqdist", &build_regular_grid<alglib::polynomialbuildeqdist>,
                               Arg("a"), Arg("b"), Arg("values"), n)
       .define_module_function("polynomialbuildcheb1", &build_regular_grid<alglib::polynomialbuildcheb1>,
                               Arg("a"), Arg("b"), Arg("values"), n)
       .define_module_function("polynomialbuildcheb2", &build_regular_grid<alglib::polynomialbuildcheb2>,
                               Arg("a"), Arg("b"), Arg("values"), n)
       .define_module_function("polynomialcalceqdist", &evaluate_regular_grid<alglib::polynomialcalceqdist>,
                               Arg("a"), Arg("b"), Arg("values"), Arg("x"), n)
       .define_module_function("polynomialcalccheb1", &evaluate_regular_grid<alglib::polynomialcalccheb1>,
                               Arg("a"), Arg("b"), Arg("values"), Arg("x"), n)
       .define_module_function("polynomialcalccheb2", &evaluate_regular_grid<alglib::polynomialcalccheb2>,
                               Arg("a"), Arg("b"), Arg("values"), Arg("x"), n)
       .define_module_function("polynomialbar2cheb", &to_coefficients<alglib::polynomialbar2cheb>)
       .define_module_function("polynomialcheb2bar", &from_coefficients<alglib::polynomialcheb2bar>,
                               Arg("coefficients"), Arg("a"), Arg("b"), n)
       .define_module_function("polynomialbar2pow", &to_coefficients<alglib::polynomialbar2pow>,
                               Arg("model"), Arg("center") = 0.0, Arg("scale") = 1.0)
       .define_module_function("polynomialpow2bar", &from_coefficients<alglib::polynomialpow2bar>,
                               Arg("coefficients"), Arg("center") = 0.0, Arg("scale") = 1.0, n)
       .define_module_function("polynomialfit", &fit_standard<polynomialfitreport, alglib::polynomialfit>,
                               Arg("x"), Arg("y"), Arg("basis"), n)
       .define_module_function("polynomialfitwc", &fit_constrained<polynomialfitreport, alglib::polynomialfitwc>,
                               Arg("x"), Arg("y"), Arg("weights"), Arg("xc"), Arg("yc"), Arg("dc"), Arg("basis"), n, k)
       .define_module_function("barycentricfitfloaterhormann", &fit_standard<barycentricfitreport, alglib::barycentricfitfloaterhormann>,
                               Arg("x"), Arg("y"), Arg("basis"), n)
       .define_module_function("barycentricfitfloaterhormannwc",
                               &fit_constrained<barycentricfitreport, alglib::barycentricfitfloaterhormannwc>,
                               Arg("x"), Arg("y"), Arg("weights"), Arg("xc"), Arg("yc"), Arg("dc"), Arg("basis"), n, k);
}
