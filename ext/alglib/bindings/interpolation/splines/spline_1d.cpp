#include "bindings.hpp"
#include <cmath>
#include "interpolation.h"
#include "interpolation/inputs.hpp"
#include <array>
#include <optional>
#include <utility>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::spline1dinterpolant;
using alglib::spline1dfitreport;
using interpolation_inputs::Length;
using interpolation_inputs::read_grid;
using interpolation_inputs::read_weights;
using interpolation_inputs::read_constraint_orders;

struct Spline
{
    spline1dinterpolant native;
    bool initialized = false;

    const spline1dinterpolant &value() const
    {
        check_initialized();
        return native;
    }

    void check_initialized() const
    {
        if (!initialized)
        {
            throw std::runtime_error("the spline has not been built");
        }
    }
};

using BasicSpline = void (*)(const real_1d_array &, const real_1d_array &, ae_int_t,
                             spline1dinterpolant &, alglib::xparams);

template <BasicSpline build>
Spline build_basic(Array x, Array y, Length n)
{
    const auto grid = read_grid(x, y, n);
    Spline result;
    build(grid.x, grid.y, grid.size, result.native, alglib::xdefault);
    result.initialized = true;
    return result;
}

void linear_buffer(Array x, Array y, Spline &result, Length n)
{
    const auto grid = read_grid(x, y, n);
    result.initialized = false;
    alglib::spline1dbuildlinearbuf(grid.x, grid.y, grid.size, result.native);
    result.initialized = true;
}

Spline cubic(Array x, Array y, Length n, ae_int_t lt, double lv, ae_int_t rt, double rv)
{
    const auto grid = read_grid(x, y, n);
    Spline result;
    try
    {
        alglib::spline1dbuildcubic(grid.x, grid.y, grid.size, lt, lv, rt, rv, result.native);
    }
    catch (const alglib::ap_error &error)
    {
        if (error.msg != "Spline1DBuildHermite: D contains infinite or NAN values!") throw;
        throw Rice::Exception(rb_eFloatDomainError, "cubic spline construction produced a nonfinite derivative");
    }
    result.initialized = true;
    return result;
}

Spline catmull_rom(Array x, Array y, Length n, ae_int_t boundary, double tension)
{
    const auto grid = read_grid(x, y, n);
    Spline result;
    alglib::spline1dbuildcatmullrom(grid.x, grid.y, grid.size, boundary, tension, result.native);
    result.initialized = true;
    return result;
}

using HermiteSpline = void (*)(const real_1d_array &, const real_1d_array &, const real_1d_array &,
                               ae_int_t, spline1dinterpolant &, alglib::xparams);

template <HermiteSpline build>
void build_hermite(Array x, Array y, Array derivatives, Spline &result, Length n)
{
    const auto grid = read_grid(x, y, n);
    if (!n && derivatives.size() != grid.size)
    {
        throw std::invalid_argument("derivatives must have the same length as x and y when n is omitted");
    }
    const auto d = real_vector(derivatives, grid.size);
    result.initialized = false;
    build(grid.x, grid.y, d, grid.size, result.native, alglib::xdefault);
    result.initialized = true;
}

Spline hermite(Array x, Array y, Array derivatives, Length n)
{
    Spline result;
    build_hermite<alglib::spline1dbuildhermite>(x, y, derivatives, result, n);
    return result;
}

template <auto function, std::size_t... indices, typename... Args>
Array vector_results(std::index_sequence<indices...>, const Args &...args)
{
    std::array<real_1d_array, sizeof...(indices)> outputs;
    function(args..., outputs[indices]..., alglib::xdefault);
    if constexpr (sizeof...(indices) == 1)
    {
        return to_ruby(outputs[0]);
    }
    else
    {
        Array result;
        for (const auto &values : outputs)
        {
            result.push(to_ruby(values));
        }
        return result;
    }
}

template <typename... Outputs>
using GridFunction = void (*)(const real_1d_array &, const real_1d_array &, ae_int_t,
                              ae_int_t, double, ae_int_t, double, Outputs &..., alglib::xparams);

template <typename... Outputs>
using Conversion = void (*)(const real_1d_array &, const real_1d_array &, ae_int_t,
                             ae_int_t, double, ae_int_t, double, const real_1d_array &, ae_int_t,
                             Outputs &..., alglib::xparams);

template <typename Signature, Signature function, std::size_t count>
Array grid_differences(Array x, Array y, Length n, ae_int_t lt, double lv, ae_int_t rt, double rv)
{
    const auto grid = read_grid(x, y, n);
    return vector_results<function>(std::make_index_sequence<count>{}, grid.x, grid.y, grid.size, lt, lv, rt, rv);
}

template <typename Signature, Signature function, std::size_t count>
Array convert_grid(Array x, Array y, Array target, Length n, Length n2, ae_int_t lt, double lv, ae_int_t rt, double rv)
{
    const auto grid = read_grid(x, y, n);
    const auto requested = real_vector(target, n2.value_or(target.size()));
    return vector_results<function>(std::make_index_sequence<count>{}, grid.x, grid.y, grid.size, lt, lv, rt, rv,
                                    requested, requested.length());
}

double evaluate(const Spline &spline, double x)
{
    const double value = alglib::spline1dcalc(spline.value(), x);
    if (std::isfinite(x) && !std::isfinite(value))
    {
        throw Rice::Exception(rb_eFloatDomainError, "spline evaluation produced a nonfinite value");
    }
    return value;
}

double integral(const Spline &spline, double x)
{
    return alglib::spline1dintegrate(spline.value(), x);
}

Array differentiate(const Spline &spline, double x)
{
    double value, first, second;
    alglib::spline1ddiff(spline.value(), x, value, first, second);
    Array result;
    result.push(value);
    result.push(first);
    result.push(second);
    return result;
}

Array unpack(const Spline &spline)
{
    ae_int_t points = 0;
    alglib::real_2d_array table;
    alglib::spline1dunpack(spline.value(), points, table);
    return to_ruby(table);
}

void transform_x(Spline &spline, double a, double b)
{
    spline.check_initialized();
    alglib::spline1dlintransx(spline.native, a, b);
}

void transform_y(Spline &spline, double a, double b)
{
    spline.check_initialized();
    alglib::spline1dlintransy(spline.native, a, b);
}

std::string serialize(const Spline &spline)
{
    std::string result;
    alglib::spline1dserialize(spline.value(), result);
    return result;
}

Spline unserialize(const std::string &source)
{
    Spline spline;
    alglib::spline1dunserialize(source, spline.native);
    spline.initialized = true;
    return spline;
}

Array fit_result(Spline &spline, spline1dfitreport &report, std::optional<ae_int_t> info = {})
{
    spline.initialized = (info ? *info : report.terminationtype) > 0;
    Array result;
    if (info)
    {
        result.push(*info);
    }
    result.push(std::move(spline), true);
    result.push(std::move(report), true);
    return result;
}

Array smooth_fit(Array x, Array y, ae_int_t basis, double lambda_ns, Length n)
{
    const auto grid = read_grid(x, y, n);
    Spline spline;
    spline1dfitreport report;
    alglib::spline1dfit(grid.x, grid.y, grid.size, basis, lambda_ns, spline.native, report);
    return fit_result(spline, report);
}

using LegacyFit = void (*)(const real_1d_array &, const real_1d_array &, ae_int_t, ae_int_t,
                           spline1dinterpolant &, spline1dfitreport &, alglib::xparams);

template <LegacyFit fit>
Array legacy_fit(Array x, Array y, ae_int_t basis, Length n)
{
    const auto grid = read_grid(x, y, n);
    Spline spline;
    spline1dfitreport report;
    fit(grid.x, grid.y, grid.size, basis, spline.native, report, alglib::xdefault);
    return fit_result(spline, report);
}

using ConstrainedFit = void (*)(const real_1d_array &, const real_1d_array &, const real_1d_array &, ae_int_t,
                                const real_1d_array &, const real_1d_array &, const alglib::integer_1d_array &,
                                ae_int_t, ae_int_t, spline1dinterpolant &, spline1dfitreport &, alglib::xparams);

template <ConstrainedFit fit>
Array constrained_fit(Array x, Array y, Array w, Array xc, Array yc, Array dc,
                      ae_int_t basis, Length n, Length k)
{
    const auto grid = read_grid(x, y, n);
    const auto weights = read_weights(w, grid, n);
    const auto constraints = read_grid(xc, yc, k);
    const auto orders = read_constraint_orders(dc, constraints, k);
    Spline spline;
    spline1dfitreport report;
    fit(grid.x, grid.y, weights, grid.size, constraints.x, constraints.y, orders, constraints.size,
        basis, spline.native, report, alglib::xdefault);
    return fit_result(spline, report);
}

Array penalized(Array x, Array y, ae_int_t basis, double rho, Length n)
{
    const auto grid = read_grid(x, y, n);
    Spline spline;
    spline1dfitreport report;
    ae_int_t info = 0;
    alglib::spline1dfitpenalized(grid.x, grid.y, grid.size, basis, rho, info, spline.native, report);
    return fit_result(spline, report, info);
}

Array penalized_weighted(Array x, Array y, Array w, ae_int_t basis, double rho, Length n)
{
    const auto grid = read_grid(x, y, n);
    const auto weights = read_weights(w, grid, n);
    Spline spline;
    spline1dfitreport report;
    ae_int_t info = 0;
    alglib::spline1dfitpenalizedw(grid.x, grid.y, weights, grid.size, basis, rho, info, spline.native, report);
    return fit_result(spline, report, info);
}
}

void bind_spline_1d(Module raw)
{
    define_class_under<Spline>(raw, "Spline1DInterpolant")
        .define_constructor(Constructor<Spline>())
        .define_method("call", &evaluate);

    interpolation_inputs::define_fit_report<spline1dfitreport>(raw, "Spline1DFitReport");

    const auto n = Arg("n") = Length{};
    const auto n2 = Arg("n2") = Length{};
    const auto lt = Arg("left_type") = ae_int_t{0};
    const auto lv = Arg("left_value") = 0.0;
    const auto rt = Arg("right_type") = ae_int_t{0};
    const auto rv = Arg("right_value") = 0.0;
    raw.define_module_function("spline1dbuildlinear", &build_basic<alglib::spline1dbuildlinear>, Arg("x"), Arg("y"), n)
       .define_module_function("spline1dbuildlinearbuf", &linear_buffer, Arg("x"), Arg("y"), Arg("buffer"), n)
       .define_module_function("spline1dbuildcubic", &cubic, Arg("x"), Arg("y"), n, lt, lv, rt, rv)
       .define_module_function("spline1dbuildcatmullrom", &catmull_rom, Arg("x"), Arg("y"), n,
                               Arg("boundary") = ae_int_t{0}, Arg("tension") = 0.0)
       .define_module_function("spline1dbuildhermite", &hermite, Arg("x"), Arg("y"), Arg("derivatives"), n)
       .define_module_function("spline1dbuildhermitebuf", &build_hermite<alglib::spline1dbuildhermitebuf>,
                               Arg("x"), Arg("y"), Arg("derivatives"), Arg("buffer"), n)
       .define_module_function("spline1dbuildakima", &build_basic<alglib::spline1dbuildakima>, Arg("x"), Arg("y"), n)
       .define_module_function("spline1dbuildakimamod", &build_basic<alglib::spline1dbuildakimamod>, Arg("x"), Arg("y"), n)
       .define_module_function("spline1dbuildmonotone", &build_basic<alglib::spline1dbuildmonotone>, Arg("x"), Arg("y"), n)
       .define_module_function("spline1dgriddiffcubic",
           &grid_differences<GridFunction<real_1d_array>, alglib::spline1dgriddiffcubic, 1>,
           Arg("x"), Arg("y"), n, lt, lv, rt, rv)
       .define_module_function("spline1dgriddiff2cubic",
           &grid_differences<GridFunction<real_1d_array, real_1d_array>, alglib::spline1dgriddiff2cubic, 2>,
           Arg("x"), Arg("y"), n, lt, lv, rt, rv)
       .define_module_function("spline1dconvcubic", &convert_grid<Conversion<real_1d_array>, alglib::spline1dconvcubic, 1>,
           Arg("x"), Arg("y"), Arg("target"), n, n2, lt, lv, rt, rv)
       .define_module_function("spline1dconvdiffcubic",
           &convert_grid<Conversion<real_1d_array, real_1d_array>, alglib::spline1dconvdiffcubic, 2>,
           Arg("x"), Arg("y"), Arg("target"), n, n2, lt, lv, rt, rv)
       .define_module_function("spline1dconvdiff2cubic",
           &convert_grid<Conversion<real_1d_array, real_1d_array, real_1d_array>, alglib::spline1dconvdiff2cubic, 3>,
           Arg("x"), Arg("y"), Arg("target"), n, n2, lt, lv, rt, rv)
       .define_module_function("spline1dcalc", &evaluate)
       .define_module_function("spline1ddiff", &differentiate)
       .define_module_function("spline1dintegrate", &integral)
       .define_module_function("spline1dunpack", &unpack)
       .define_module_function("spline1dlintransx", &transform_x)
       .define_module_function("spline1dlintransy", &transform_y)
       .define_module_function("spline1dserialize", &serialize)
       .define_module_function("spline1dunserialize", &unserialize)
       .define_module_function("spline1dfit", &smooth_fit, Arg("x"), Arg("y"), Arg("basis"), Arg("lambda_ns"), n)
       .define_module_function("spline1dfitcubic", &legacy_fit<alglib::spline1dfitcubic>,
                               Arg("x"), Arg("y"), Arg("basis"), n)
       .define_module_function("spline1dfithermite", &legacy_fit<alglib::spline1dfithermite>,
                               Arg("x"), Arg("y"), Arg("basis"), n)
       .define_module_function("spline1dfithermitedeprecated", &legacy_fit<alglib::spline1dfithermitedeprecated>,
                               Arg("x"), Arg("y"), Arg("basis"), n)
       .define_module_function("spline1dfitcubicwc", &constrained_fit<alglib::spline1dfitcubicwc>,
                               Arg("x"), Arg("y"), Arg("weights"), Arg("xc"), Arg("yc"), Arg("dc"),
                               Arg("basis"), n, Arg("k") = Length{})
       .define_module_function("spline1dfithermitewc", &constrained_fit<alglib::spline1dfithermitewc>,
                               Arg("x"), Arg("y"), Arg("weights"), Arg("xc"), Arg("yc"), Arg("dc"),
                               Arg("basis"), n, Arg("k") = Length{})
       .define_module_function("spline1dfitpenalized", &penalized, Arg("x"), Arg("y"), Arg("basis"), Arg("rho"), n)
       .define_module_function("spline1dfitpenalizedw", &penalized_weighted,
                               Arg("x"), Arg("y"), Arg("weights"), Arg("basis"), Arg("rho"), n);
}

}
