#include "bindings.hpp"
#include "interpolation.h"
#include "interpolation/inputs.hpp"
#include <array>
#include <cmath>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::pspline2interpolant;
using alglib::pspline3interpolant;
using alglib::real_1d_array;
using interpolation_inputs::Length;

template <typename Spline, ae_int_t Dimensions, auto build, bool Periodic = false>
Spline make_spline(Array points, ae_int_t spline_type, ae_int_t parameterization, Length count)
{
    const auto n = count.value_or(points.size());
    const auto coordinates = real_matrix(points, n, Dimensions);
    for (ae_int_t row = 0; row < n; ++row)
    {
        bool equals_previous = row > 0 || (Periodic && n > 1);
        const auto previous = row == 0 ? n - 1 : row - 1;
        for (ae_int_t axis = 0; axis < Dimensions; ++axis)
        {
            const auto coordinate = coordinates[row][axis];
            if (!std::isfinite(coordinate))
            {
                throw std::invalid_argument("spline coordinates must be finite");
            }
            equals_previous = equals_previous && coordinate == coordinates[previous][axis];
        }
        if (equals_previous)
        {
            throw std::invalid_argument("consecutive spline knots must be distinct");
        }
    }
    Spline result;
    build(coordinates, n, spline_type, parameterization, result, alglib::xdefault);
    return result;
}

template <typename Spline, auto function>
Array parameter_values(const Spline &spline)
{
    real_1d_array values;
    ae_int_t count = 0;
    function(spline, count, values, alglib::xdefault);
    return to_ruby(values, count);
}

template <std::size_t Dimensions>
Array coordinates(const std::array<double, Dimensions> &values)
{
    Array result;
    for (double value : values)
    {
        result.push(value);
    }
    return result;
}

template <typename Spline, std::size_t Dimensions, auto function>
Array evaluate(const Spline &spline, double t)
{
    std::array<double, Dimensions> values{};
    if constexpr (Dimensions == 2)
    {
        function(spline, t, values[0], values[1], alglib::xdefault);
    }
    else
    {
        function(spline, t, values[0], values[1], values[2], alglib::xdefault);
    }
    return coordinates(values);
}

template <typename Spline, std::size_t Dimensions, auto function>
Array first_derivative(const Spline &spline, double t)
{
    std::array<double, Dimensions> point{}, tangent{};
    if constexpr (Dimensions == 2)
    {
        function(spline, t, point[0], tangent[0], point[1], tangent[1], alglib::xdefault);
    }
    else
    {
        function(spline, t, point[0], tangent[0], point[1], tangent[1], point[2], tangent[2], alglib::xdefault);
    }
    Array result;
    result.push(coordinates(point));
    result.push(coordinates(tangent));
    return result;
}

template <typename Spline, std::size_t Dimensions, auto function>
Array second_derivative(const Spline &spline, double t)
{
    std::array<double, Dimensions> point{}, tangent{}, curvature{};
    if constexpr (Dimensions == 2)
    {
        function(spline, t, point[0], tangent[0], curvature[0],
                 point[1], tangent[1], curvature[1], alglib::xdefault);
    }
    else
    {
        function(spline, t, point[0], tangent[0], curvature[0],
                 point[1], tangent[1], curvature[1], point[2], tangent[2], curvature[2], alglib::xdefault);
    }
    Array result;
    result.push(coordinates(point));
    result.push(coordinates(tangent));
    result.push(coordinates(curvature));
    return result;
}

template <typename Spline, auto function>
double arc_length(const Spline &spline, double start, double finish)
{
    if (!std::isfinite(start) || !std::isfinite(finish))
    {
        throw std::invalid_argument("arc endpoints must be finite");
    }
    return function(spline, start, finish, alglib::xdefault);
}
}

void bind_parametric_splines(Module raw)
{
    define_class_under<pspline2interpolant>(raw, "PSpline2Interpolant")
        .define_method("call", &evaluate<pspline2interpolant, 2, alglib::pspline2calc>, Arg("t"));
    define_class_under<pspline3interpolant>(raw, "PSpline3Interpolant")
        .define_method("call", &evaluate<pspline3interpolant, 3, alglib::pspline3calc>, Arg("t"));

    const Arg points("points"), type("spline_type"), parameterization("parameterization");
    const Arg model("model"), t("t"), start("start"), finish("finish");
    raw.define_module_function("pspline2build", &make_spline<pspline2interpolant, 2, alglib::pspline2build>,
                               points, type, parameterization, Arg("n") = Length{})
       .define_module_function("pspline3build", &make_spline<pspline3interpolant, 3, alglib::pspline3build>,
                               points, type, parameterization, Arg("n") = Length{})
       .define_module_function("pspline2buildperiodic", &make_spline<pspline2interpolant, 2, alglib::pspline2buildperiodic, true>,
                               points, type, parameterization, Arg("n") = Length{})
       .define_module_function("pspline3buildperiodic", &make_spline<pspline3interpolant, 3, alglib::pspline3buildperiodic, true>,
                               points, type, parameterization, Arg("n") = Length{})
       .define_module_function("pspline2parametervalues", &parameter_values<pspline2interpolant, alglib::pspline2parametervalues>, model)
       .define_module_function("pspline3parametervalues", &parameter_values<pspline3interpolant, alglib::pspline3parametervalues>, model)
       .define_module_function("pspline2calc", &evaluate<pspline2interpolant, 2, alglib::pspline2calc>, model, t)
       .define_module_function("pspline3calc", &evaluate<pspline3interpolant, 3, alglib::pspline3calc>, model, t)
       .define_module_function("pspline2tangent", &evaluate<pspline2interpolant, 2, alglib::pspline2tangent>, model, t)
       .define_module_function("pspline3tangent", &evaluate<pspline3interpolant, 3, alglib::pspline3tangent>, model, t)
       .define_module_function("pspline2diff", &first_derivative<pspline2interpolant, 2, alglib::pspline2diff>, model, t)
       .define_module_function("pspline3diff", &first_derivative<pspline3interpolant, 3, alglib::pspline3diff>, model, t)
       .define_module_function("pspline2diff2", &second_derivative<pspline2interpolant, 2, alglib::pspline2diff2>, model, t)
       .define_module_function("pspline3diff2", &second_derivative<pspline3interpolant, 3, alglib::pspline3diff2>, model, t)
       .define_module_function("pspline2arclength", &arc_length<pspline2interpolant, alglib::pspline2arclength>, model, start, finish)
       .define_module_function("pspline3arclength", &arc_length<pspline3interpolant, alglib::pspline3arclength>, model, start, finish);
}
}
