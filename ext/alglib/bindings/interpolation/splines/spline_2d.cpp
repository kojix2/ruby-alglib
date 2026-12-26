#include "bindings.hpp"
#include "interpolation/splines/spline_2d.hpp"
#include "interpolation/splines/spline_grids.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::boolean_1d_array;
using alglib::real_1d_array;
using alglib::real_2d_array;
using alglib::spline2dinterpolant;
using interpolation_inputs::Length;
using spline_grids::check_axis;
using spline_grids::element_count;
using spline_grids::read_axis;

struct Grid
{
    real_1d_array x;
    real_1d_array y;
    ae_int_t nodes;
    ae_int_t values;
};

Grid read_grid(Array x, Array y, ae_int_t components, Length nx, Length ny)
{
    const auto n = nx.value_or(x.size());
    const auto m = ny.value_or(y.size());
    const auto nodes = element_count({n, m});
    // Bicubic interpolants store the values and three derivative tables.
    const auto count = element_count({n, m, components}, 4 * sizeof(double));
    return {read_axis(x, n), read_axis(y, m), nodes, count};
}

real_1d_array read_grid_values(Array data, ae_int_t count)
{
    const auto f = real_vector(data, count);
    for (ae_int_t index = 0; index < count; ++index)
    {
        if (!std::isfinite(f[index]))
        {
            throw std::invalid_argument("grid values must be finite");
        }
    }
    return f;
}

real_1d_array read_present_values(Array data, const Grid &grid, const boolean_1d_array &missing, ae_int_t components)
{
    if (data.size() < grid.values)
    {
        throw std::invalid_argument("the values array must have an entry for each node and component");
    }
    real_1d_array result;
    result.setlength(grid.values);
    for (ae_int_t i = 0; i < grid.values; ++i)
    {
        if (missing[i / components])
        {
            result[i] = 0.0;
        }
        else
        {
            const auto value = Rice::detail::From_Ruby<double>().convert(data[i].value());
            if (!std::isfinite(value))
            {
                throw std::invalid_argument("unmasked grid values must be finite");
            }
            result[i] = value;
        }
    }
    return result;
}

using RegularBuild = void (*)(const real_1d_array &, ae_int_t, const real_1d_array &, ae_int_t,
                              const real_1d_array &, ae_int_t, spline2dinterpolant &, alglib::xparams);

template <RegularBuild function>
void build_into(Array x, Array y, Array values, ae_int_t components, Spline2D &model, Length nx, Length ny)
{
    const auto grid = read_grid(x, y, components, nx, ny);
    const auto f = read_grid_values(values, grid.values);
    model.initialized = false;
    function(grid.x, grid.x.length(), grid.y, grid.y.length(), f, components, model.native, alglib::xdefault);
    model.initialized = true;
}

template <RegularBuild function>
Spline2D build_regular(Array x, Array y, Array values, ae_int_t components, Length nx, Length ny)
{
    Spline2D model;
    build_into<function>(x, y, values, components, model, nx, ny);
    return model;
}

template <auto function>
void build_missing_into(Array x, Array y, Array values, Array missing, ae_int_t components, Spline2D &model,
                        Length nx, Length ny)
{
    const auto grid = read_grid(x, y, components, nx, ny);
    const auto mask = boolean_vector(missing, grid.nodes);
    const auto f = read_present_values(values, grid, mask, components);
    model.initialized = false;
    function(grid.x, grid.x.length(), grid.y, grid.y.length(), f, mask, components, model.native, alglib::xdefault);
    model.initialized = true;
}

template <auto function>
Spline2D build_missing(Array x, Array y, Array values, Array missing, ae_int_t components, Length nx, Length ny)
{
    Spline2D model;
    build_missing_into<function>(x, y, values, missing, components, model, nx, ny);
    return model;
}

template <auto function>
Spline2D build_scalar(Array x, Array y, Array values, Length nx, Length ny)
{
    const auto grid = read_grid(x, y, 1, nx, ny);
    const auto f = real_matrix(values, grid.y.length(), grid.x.length());
    Spline2D model;
    function(grid.x, grid.y, f, grid.y.length(), grid.x.length(), model.native, alglib::xdefault);
    model.initialized = true;
    return model;
}

const spline2dinterpolant &scalar_model(const Spline2D &model)
{
    const auto &native = model.value();
    if (native.c_ptr()->d != 1)
    {
        throw std::invalid_argument("scalar operation requires a single-component spline");
    }
    return native;
}

const spline2dinterpolant &vector_component(const Spline2D &model, ae_int_t component)
{
    const auto &native = model.value();
    if (component < 0 || component >= native.c_ptr()->d)
    {
        throw std::invalid_argument("component index is outside the spline output");
    }
    return native;
}

double calc(const Spline2D &model, double x, double y)
{
    return alglib::spline2dcalc(scalar_model(model), x, y);
}

double calc_component(const Spline2D &model, double x, double y, ae_int_t component)
{
    return alglib::spline2dcalcvi(vector_component(model, component), x, y, component);
}

Array calc_vector(const Spline2D &model, double x, double y)
{
    real_1d_array output;
    alglib::spline2dcalcv(model.value(), x, y, output);
    return to_ruby(output);
}

Array calc_buffer(const Spline2D &model, double x, double y, Array output)
{
    const auto &native = model.value();
    real_1d_array values;
    values.setlength(native.c_ptr()->d);
    alglib::spline2dcalcvbuf(native, x, y, values);
    return write_vector_buffer(output, values);
}

template <typename... Values>
Array value_array(Values... values)
{
    Array result;
    (result.push(values), ...);
    return result;
}

Object call(const Spline2D &model, double x, double y)
{
    if (model.value().c_ptr()->d == 1)
    {
        return Object(Rice::detail::To_Ruby<double>().convert(calc(model, x, y)));
    }
    return calc_vector(model, x, y);
}

Array derivatives(const Spline2D &model, double x, double y, ae_int_t component)
{
    double f = 0.0, fx = 0.0, fy = 0.0;
    alglib::spline2ddiffvi(vector_component(model, component), x, y, component, f, fx, fy);
    return value_array(f, fx, fy);
}

Array derivatives_scalar(const Spline2D &model, double x, double y)
{
    double f = 0.0, fx = 0.0, fy = 0.0;
    alglib::spline2ddiff(scalar_model(model), x, y, f, fx, fy);
    return value_array(f, fx, fy);
}

Array second_derivatives(const Spline2D &model, double x, double y, ae_int_t component)
{
    double f = 0.0, fx = 0.0, fy = 0.0, fxx = 0.0, fxy = 0.0, fyy = 0.0;
    alglib::spline2ddiff2vi(vector_component(model, component), x, y, component, f, fx, fy, fxx, fxy, fyy);
    return value_array(f, fx, fy, fxx, fxy, fyy);
}

Array second_derivatives_scalar(const Spline2D &model, double x, double y)
{
    double f = 0.0, fx = 0.0, fy = 0.0, fxx = 0.0, fxy = 0.0, fyy = 0.0;
    alglib::spline2ddiff2(scalar_model(model), x, y, f, fx, fy, fxx, fxy, fyy);
    return value_array(f, fx, fy, fxx, fxy, fyy);
}

Spline2D copy(const Spline2D &model)
{
    Spline2D result;
    alglib::spline2dcopy(model.value(), result.native);
    result.initialized = true;
    return result;
}

std::string serialize(const Spline2D &model)
{
    std::string text;
    alglib::spline2dserialize(model.value(), text);
    return text;
}

Spline2D unserialize(const std::string &text)
{
    Spline2D result;
    alglib::spline2dunserialize(text, result.native);
    const auto &grid = *result.native.c_ptr();
    if (grid.x.cnt < grid.n || grid.y.cnt < grid.m || grid.d < 1 || (grid.stype != -1 && grid.stype != -3))
    {
        throw std::invalid_argument("invalid serialized spline grid");
    }
    check_axis(grid.x.ptr.p_double, grid.n);
    check_axis(grid.y.ptr.p_double, grid.m);
    const auto tables = grid.stype == -3 ? 4 : 1;
    if (grid.f.cnt < element_count({grid.n, grid.m, grid.d, tables}))
    {
        throw std::invalid_argument("serialized spline grid is missing coefficients");
    }
    if (grid.hasmissingcells &&
        (grid.ismissingnode.cnt < element_count({grid.n, grid.m}) ||
         grid.ismissingcell.cnt < element_count({grid.n - 1, grid.m - 1})))
    {
        throw std::invalid_argument("serialized spline grid is missing mask entries");
    }
    result.initialized = true;
    return result;
}

void transform_coordinates(Spline2D &model, double ax, double bx, double ay, double by)
{
    spline2dinterpolant updated(model.value());
    alglib::spline2dlintransxy(updated, ax, bx, ay, by);
    const auto &grid = *updated.c_ptr();
    check_axis(grid.x.ptr.p_double, grid.n);
    check_axis(grid.y.ptr.p_double, grid.m);
    model.native = updated;
}

void transform_values(Spline2D &model, double a, double b)
{
    spline2dinterpolant updated(model.value());
    alglib::spline2dlintransf(updated, a, b);
    model.native = updated;
}

template <auto function>
Array resample(Array values, ae_int_t height, ae_int_t width, Length old_height, Length old_width)
{
    const auto original = real_matrix(values, old_height, old_width);
    if (height < 2 || width < 2 || original.rows() < 2 || original.cols() < 2)
    {
        throw std::invalid_argument("resampling requires at least two nodes on each axis");
    }
    element_count({height, width}, sizeof(double) + 64);
    constexpr auto limit = std::numeric_limits<ae_int_t>::max();
    if (original.rows() - 1 > limit / (height - 1) || original.cols() - 1 > limit / (width - 1))
    {
        throw std::range_error("resampling index exceeds the native integer range");
    }
    real_2d_array output;
    function(original, original.rows(), original.cols(), output, height, width, alglib::xdefault);
    return to_ruby(output);
}

Array unpack(const Spline2D &model)
{
    const auto &native = scalar_model(model);
    const auto &grid = *native.c_ptr();
    element_count({grid.m - 1, grid.n - 1}, 20 * sizeof(double) + 64);
    ae_int_t m = 0, n = 0;
    real_2d_array table;
    alglib::spline2dunpack(native, m, n, table);
    Array result;
    result.push(m);
    result.push(n);
    result.push(to_ruby(table));
    return result;
}

Array unpack_vector(const Spline2D &model)
{
    const auto &native = model.value();
    const auto &grid = *native.c_ptr();
    element_count({grid.m - 1, grid.n - 1, grid.d}, 21 * sizeof(double) + 64);
    ae_int_t m = 0, n = 0, d = 0;
    real_2d_array table;
    alglib::spline2dunpackv(native, m, n, d, table);
    Array result;
    result.push(m);
    result.push(n);
    result.push(d);
    result.push(to_ruby(table));
    return result;
}
}

void bind_spline_2d(Module raw)
{
    const Arg x("x"), y("y"), model("model"), values("values"), missing("missing"), component("component");
    define_class_under<Spline2D>(raw, "Spline2DInterpolant")
        .define_constructor(Constructor<Spline2D>())
        .define_method("call", &call, x, y);

    raw.define_module_function("spline2dbuildbilinear", &build_scalar<alglib::spline2dbuildbilinear>,
                               x, y, values, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("spline2dbuildbicubic", &build_scalar<alglib::spline2dbuildbicubic>,
                               x, y, values, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("spline2dbuildbilinearv", &build_regular<alglib::spline2dbuildbilinearv>,
                               x, y, values, Arg("components") = ae_int_t{1}, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("spline2dbuildbicubicv", &build_regular<alglib::spline2dbuildbicubicv>,
                               x, y, values, Arg("components") = ae_int_t{1}, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("spline2dbuildbilinearvbuf", &build_into<alglib::spline2dbuildbilinearvbuf>,
                               x, y, values, Arg("components"), model, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("spline2dbuildbicubicvbuf", &build_into<alglib::spline2dbuildbicubicvbuf>,
                               x, y, values, Arg("components"), model, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("spline2dbuildbilinearmissing", &build_missing<alglib::spline2dbuildbilinearmissing>,
                               x, y, values, missing, Arg("components") = ae_int_t{1}, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("spline2dbuildbicubicmissing", &build_missing<alglib::spline2dbuildbicubicmissing>,
                               x, y, values, missing, Arg("components") = ae_int_t{1}, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("spline2dbuildbilinearmissingbuf", &build_missing_into<alglib::spline2dbuildbilinearmissingbuf>,
                               x, y, values, missing, Arg("components"), model, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("spline2dbuildbicubicmissingbuf", &build_missing_into<alglib::spline2dbuildbicubicmissingbuf>,
                               x, y, values, missing, Arg("components"), model, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("spline2dcalc", &calc, model, x, y)
       .define_module_function("spline2dcalcvi", &calc_component, model, x, y, component)
       .define_module_function("spline2dcalcv", &calc_vector, model, x, y)
       .define_module_function("spline2dcalcvbuf", &calc_buffer, model, x, y, Arg("output"))
       .define_module_function("spline2ddiff", &derivatives_scalar, model, x, y)
       .define_module_function("spline2ddiffvi", &derivatives, model, x, y, component)
       .define_module_function("spline2ddiff2", &second_derivatives_scalar, model, x, y)
       .define_module_function("spline2ddiff2vi", &second_derivatives, model, x, y, component)
       .define_module_function("spline2dcopy", &copy, model)
       .define_module_function("spline2dserialize", &serialize, model)
       .define_module_function("spline2dunserialize", &unserialize, Arg("text"))
       .define_module_function("spline2dlintransxy", &transform_coordinates, model, Arg("ax"), Arg("bx"), Arg("ay"), Arg("by"))
       .define_module_function("spline2dlintransf", &transform_values, model, Arg("a"), Arg("b"))
       .define_module_function("spline2dresamplebicubic", &resample<alglib::spline2dresamplebicubic>,
                               values, Arg("height"), Arg("width"), Arg("old_height") = Length{}, Arg("old_width") = Length{})
       .define_module_function("spline2dresamplebilinear", &resample<alglib::spline2dresamplebilinear>,
                               values, Arg("height"), Arg("width"), Arg("old_height") = Length{}, Arg("old_width") = Length{})
       .define_module_function("spline2dunpack", &unpack, model)
       .define_module_function("spline2dunpackv", &unpack_vector, model);
}
}
