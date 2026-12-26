#include "bindings.hpp"
#include "interpolation/splines/spline_2d.hpp"
#include "interpolation/splines/spline_grids.hpp"
#include <array>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using interpolation_inputs::Length;
using spline_grids::element_count;
using spline_grids::read_axis;

struct Boundary
{
    ae_int_t order = 0;
    real_1d_array derivatives;
};

Boundary read_boundary(Object description, ae_int_t length)
{
    if (description.is_nil())
    {
        return {};
    }
    if (!RB_TYPE_P(description.value(), RUBY_T_ARRAY))
    {
        throw std::invalid_argument("boundary must be nil or [order, derivatives]");
    }
    const Array spec(description);
    if (spec.size() != 2)
    {
        throw std::invalid_argument("boundary must be nil or [order, derivatives]");
    }
    const auto order = Rice::detail::From_Ruby<ae_int_t>().convert(spec[0].value());
    if (order == 0)
    {
        return {};
    }
    if (order < 0 || order > 2 || !RB_TYPE_P(spec[1].value(), RUBY_T_ARRAY))
    {
        throw std::invalid_argument("a clamped edge requires derivative order 1 or 2 and an array of derivatives");
    }
    return {order, real_vector(Array(spec[1]), length)};
}

real_1d_array read_corners(Object description, ae_int_t components, const std::array<bool, 4> &required)
{
    real_1d_array result;
    result.setlength(element_count({4, components}));
    for (ae_int_t i = 0; i < result.length(); ++i)
    {
        result[i] = 0.0;
    }
    if (std::none_of(required.begin(), required.end(), [](bool value) { return value; }))
    {
        return result;
    }
    if (!RB_TYPE_P(description.value(), RUBY_T_ARRAY))
    {
        throw std::invalid_argument("mixed derivatives are required where two clamped edges meet");
    }
    const Array values(description);
    for (ae_int_t corner = 0; corner < 4; ++corner)
    {
        if (required[corner])
        {
            const auto first = corner * components;
            const auto derivatives = real_vector_slice(values, first, components);
            for (ae_int_t component = 0; component < components; ++component)
            {
                result[first + component] = derivatives[component];
            }
        }
    }
    return result;
}

Spline2D hermite(Array x, Array y, Array data, Array dx, Array dy, Array dxy, ae_int_t components, Length nx, Length ny)
{
    const auto xx = read_axis(x, nx);
    const auto yy = read_axis(y, ny);
    const auto count = element_count({xx.length(), yy.length(), components}, 4 * sizeof(double));
    Spline2D model;
    alglib::spline2dbuildhermitev(xx, xx.length(), yy, yy.length(), real_vector(data, count),
                                 real_vector(dx, count), real_vector(dy, count), real_vector(dxy, count),
                                 components, model.native);
    model.initialized = true;
    return model;
}

Spline2D clamped(Array x, Array y, Array data, Object bottom, Object top, Object left, Object right,
                 Object mixed, ae_int_t components, Length nx, Length ny)
{
    const auto xx = read_axis(x, nx);
    const auto yy = read_axis(y, ny);
    const auto count = element_count({xx.length(), yy.length(), components}, 4 * sizeof(double));
    const auto x_edge = xx.length() * components;
    const auto y_edge = yy.length() * components;
    const auto btm = read_boundary(bottom, x_edge);
    const auto high = read_boundary(top, x_edge);
    const auto lo = read_boundary(left, y_edge);
    const auto hi = read_boundary(right, y_edge);
    const auto corners = read_corners(mixed, components, {btm.order && lo.order, btm.order && hi.order,
                                                          high.order && lo.order, high.order && hi.order});

    Spline2D model;
    alglib::spline2dbuildclampedv(xx, xx.length(), yy, yy.length(), btm.derivatives, btm.order, high.derivatives, high.order,
                                lo.derivatives, lo.order, hi.derivatives, hi.order, corners,
                                real_vector(data, count), components, model.native);
    model.initialized = true;
    return model;
}
}

void bind_spline_2d_boundaries(Module raw)
{
    const Arg x("x"), y("y"), values("values");
    raw.define_module_function("spline2dbuildhermitev", &hermite, x, y, values, Arg("dx"), Arg("dy"), Arg("dxy"),
                               Arg("components") = ae_int_t{1}, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("spline2dbuildclampedv", &clamped, x, y, values,
                               Arg("bottom") = Object(Qnil), Arg("top") = Object(Qnil),
                               Arg("left") = Object(Qnil), Arg("right") = Object(Qnil), Arg("mixed") = Object(Qnil),
                               Arg("components") = ae_int_t{1}, Arg("nx") = Length{}, Arg("ny") = Length{});
}
}
