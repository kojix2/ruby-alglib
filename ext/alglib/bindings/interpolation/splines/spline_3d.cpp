#include "bindings.hpp"
#include "interpolation.h"
#include "interpolation/splines/spline_grids.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::real_2d_array;
using alglib::spline3dinterpolant;
using interpolation_inputs::Length;
using spline_grids::check_axis;
using spline_grids::element_count;
using spline_grids::read_axis;

struct Spline3D
{
    spline3dinterpolant native;
    bool initialized = false;

    const spline3dinterpolant &value() const
    {
        if (!initialized)
        {
            throw std::runtime_error("the spline has not been built");
        }
        return native;
    }
};

template <auto function>
void build_model(Array x, Array y, Array z, Array data, ae_int_t components, Spline3D &model, Length nx, Length ny, Length nz)
{
    const auto ax = read_axis(x, nx);
    const auto ay = read_axis(y, ny);
    const auto az = read_axis(z, nz);
    const auto count = element_count({ax.length(), ay.length(), az.length(), components});
    const auto values = real_vector(data, count);
    for (ae_int_t i = 0; i < count; ++i)
    {
        if (!std::isfinite(values[i]))
        {
            throw std::invalid_argument("grid values must be finite");
        }
    }
    model.initialized = false;
    function(ax, ax.length(), ay, ay.length(), az, az.length(), values, components, model.native, alglib::xdefault);
    model.initialized = true;
}

Spline3D build(Array x, Array y, Array z, Array data, ae_int_t components, Length nx, Length ny, Length nz)
{
    Spline3D model;
    build_model<alglib::spline3dbuildtrilinearv>(x, y, z, data, components, model, nx, ny, nz);
    return model;
}

double scalar(const Spline3D &model, double x, double y, double z)
{
    const auto &native = model.value();
    if (native.c_ptr()->d != 1)
    {
        throw std::invalid_argument("scalar evaluation requires a single-component spline");
    }
    return alglib::spline3dcalc(native, x, y, z);
}

Array vector(const Spline3D &model, double x, double y, double z)
{
    real_1d_array values;
    alglib::spline3dcalcv(model.value(), x, y, z, values);
    return to_ruby(values);
}

Array vector_buffer(const Spline3D &model, double x, double y, double z, Array output)
{
    const auto &native = model.value();
    real_1d_array values;
    values.setlength(native.c_ptr()->d);
    alglib::spline3dcalcvbuf(native, x, y, z, values);
    return write_vector_buffer(output, values);
}

Object call(const Spline3D &model, double x, double y, double z)
{
    if (model.value().c_ptr()->d == 1)
    {
        return Object(Rice::detail::To_Ruby<double>().convert(scalar(model, x, y, z)));
    }
    return vector(model, x, y, z);
}

void transform_coordinates(Spline3D &model, double ax, double bx, double ay, double by, double az, double bz)
{
    spline3dinterpolant updated(model.value());
    alglib::spline3dlintransxyz(updated, ax, bx, ay, by, az, bz);
    const auto &grid = *updated.c_ptr();
    check_axis(grid.x.ptr.p_double, grid.n);
    check_axis(grid.y.ptr.p_double, grid.m);
    check_axis(grid.z.ptr.p_double, grid.l);
    model.native = updated;
}

void transform_values(Spline3D &model, double a, double b)
{
    spline3dinterpolant updated(model.value());
    alglib::spline3dlintransf(updated, a, b);
    model.native = updated;
}

Array resample(Array values, ae_int_t oz, ae_int_t oy, ae_int_t ox, ae_int_t nz, ae_int_t ny, ae_int_t nx)
{
    if (ox < 2 || oy < 2 || oz < 2 || nx < 2 || ny < 2 || nz < 2)
    {
        throw std::invalid_argument("resampling requires at least two nodes on each axis");
    }
    const auto count = element_count({ox, oy, oz});
    element_count({nx, ny, nz});
    constexpr auto limit = std::numeric_limits<ae_int_t>::max();
    if (ox - 1 > limit / (nx - 1) || oy - 1 > limit / (ny - 1) || oz - 1 > limit / (nz - 1))
    {
        throw std::range_error("resampling index exceeds the native integer range");
    }
    real_1d_array result;
    alglib::spline3dresampletrilinear(real_vector(values, count), oz, oy, ox, nz, ny, nx, result);
    return to_ruby(result);
}

Array unpack(const Spline3D &model)
{
    const auto &native = model.value();
    const auto &grid = *native.c_ptr();
    element_count({grid.n - 1, grid.m - 1, grid.l - 1, grid.d}, 14 * sizeof(double) + 64);
    ae_int_t n = 0, m = 0, l = 0, d = 0, type = 0;
    real_2d_array coefficients;
    alglib::spline3dunpackv(native, n, m, l, d, type, coefficients);
    Array result;
    result.push(n);
    result.push(m);
    result.push(l);
    result.push(d);
    result.push(type);
    result.push(to_ruby(coefficients));
    return result;
}
}

void bind_spline_3d(Module raw)
{
    const Arg x("x"), y("y"), z("z"), model("model"), values("values");
    define_class_under<Spline3D>(raw, "Spline3DInterpolant")
        .define_constructor(Constructor<Spline3D>())
        .define_method("call", &call, x, y, z);

    raw.define_module_function("spline3dbuildtrilinearv", &build, x, y, z, values, Arg("components") = ae_int_t{1},
                               Arg("nx") = Length{}, Arg("ny") = Length{}, Arg("nz") = Length{})
       .define_module_function("spline3dbuildtrilinearvbuf", &build_model<alglib::spline3dbuildtrilinearvbuf>,
                               x, y, z, values, Arg("components"), model,
                               Arg("nx") = Length{}, Arg("ny") = Length{}, Arg("nz") = Length{})
       .define_module_function("spline3dcalc", &scalar, model, x, y, z)
       .define_module_function("spline3dcalcv", &vector, model, x, y, z)
       .define_module_function("spline3dcalcvbuf", &vector_buffer, model, x, y, z, Arg("output"))
       .define_module_function("spline3dlintransxyz", &transform_coordinates,
                               model, Arg("ax"), Arg("bx"), Arg("ay"), Arg("by"), Arg("az"), Arg("bz"))
       .define_module_function("spline3dlintransf", &transform_values, model, Arg("a"), Arg("b"))
       .define_module_function("spline3dresampletrilinear", &resample, values, Arg("old_z"), Arg("old_y"), Arg("old_x"),
                               Arg("new_z"), Arg("new_y"), Arg("new_x"))
       .define_module_function("spline3dunpackv", &unpack, model);
}
}
