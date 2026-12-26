#include "bindings.hpp"
#include "interpolation.h"
#include "support/arrays.hpp"
#include "support/native_worker.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::idwbuilder;
using alglib::idwcalcbuffer;
using alglib::idwmodel;
using alglib::idwreport;
using alglib::real_1d_array;
using Length = std::optional<ae_int_t>;

struct Builder
{
    idwbuilder native;
    bool fitting = false;

    void ensure_available() const
    {
        if (fitting)
        {
            throw std::runtime_error("this IDW builder is already fitting a model");
        }
    }
};

struct Model
{
    std::shared_ptr<idwmodel> native = std::make_shared<idwmodel>();
};

struct CalculationBuffer
{
    idwcalcbuffer native;
    std::shared_ptr<const idwmodel> owner;
};

constexpr auto element_limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));

void check_dimensions(ae_int_t nx, ae_int_t ny)
{
    if (nx <= 0 || ny <= 0 || ny >= element_limit || nx > (element_limit - ny) / 2)
    {
        throw std::invalid_argument("invalid IDW input or output dimension");
    }
}

Builder create(ae_int_t nx, ae_int_t ny)
{
    check_dimensions(nx, ny);
    Builder builder;
    alglib::idwbuildercreate(nx, ny, builder.native);
    return builder;
}

template <auto function, typename... Args>
void configure(Builder &builder, Args... args)
{
    builder.ensure_available();
    function(builder.native, args..., alglib::xdefault);
}

void set_points(Builder &builder, Array input, Length count)
{
    builder.ensure_available();
    const auto &state = *builder.native.c_ptr();
    const auto rows = count.value_or(input.size());
    const auto width = state.nx + state.ny;
    if (rows > element_limit / width)
    {
        throw std::range_error("IDW dataset exceeds the native storage range");
    }
    const auto points = real_matrix(input, rows, width);
    builder.ensure_available();
    alglib::idwbuildersetpoints(builder.native, points, rows);
}

double default_radius(const alglib_impl::idwbuilder &data)
{
    const auto stride = data.nx + data.ny;
    double radius = 0.0;
    for (ae_int_t axis = 0; axis < data.nx; ++axis)
    {
        double low = data.xy.ptr.p_double[axis];
        double high = low;
        for (ae_int_t row = 1; row < data.npoints; ++row)
        {
            const auto value = data.xy.ptr.p_double[row * stride + axis];
            low = std::min(low, value);
            high = std::max(high, value);
        }
        radius = std::hypot(radius, high - low);
    }
    return radius == 0.0 ? 1.0 : radius;
}

struct FitGuard
{
    Builder &builder;
    double saved_radius;

    FitGuard(Builder &builder, double radius) : builder(builder), saved_radius(builder.native.c_ptr()->r0)
    {
        builder.native.c_ptr()->r0 = radius;
        builder.fitting = true;
    }

    ~FitGuard()
    {
        builder.native.c_ptr()->r0 = saved_radius;
        builder.fitting = false;
    }
};

Array fit(Builder &builder)
{
    builder.ensure_available();
    const auto &data = *builder.native.c_ptr();
    auto radius = data.r0;
    if (data.algotype == 2 && data.npoints > 0)
    {
        const auto width_limit = element_limit / data.npoints;
        if (width_limit <= data.nx || data.nlayers >= (width_limit - data.nx) / data.ny)
        {
            throw std::range_error("IDW layer size exceeds the native storage range");
        }
        if (radius == 0.0)
        {
            // ALGLIB initializes the default radius to zero but requires a positive radius in its solver.
            radius = default_radius(data);
        }
        if (!std::isfinite(radius) || radius * std::pow(0.5, data.nlayers - 1) == 0.0)
        {
            throw std::range_error("IDW search radius is outside the native floating-point range");
        }
    }
    Model model;
    idwreport report;
    {
        FitGuard guard(builder, radius);
        without_gvl([&] { alglib::idwfit(builder.native, *model.native, report); });
    }
    Array result;
    if (std::isfinite(report.rmserror)) result.push(std::move(model), true);
    else result.push(Object(Qnil));
    result.push(std::move(report), true);
    return result;
}

double progress(const Builder &builder)
{
    return alglib::idwpeekprogress(builder.native);
}

CalculationBuffer create_buffer(const Model &model)
{
    CalculationBuffer buffer;
    alglib::idwcreatecalcbuffer(*model.native, buffer.native);
    buffer.owner = model.native;
    return buffer;
}

template <auto function, typename... Coordinates>
double evaluate_scalar(Model &model, Coordinates... values)
{
    const auto &dimensions = *model.native->c_ptr();
    if (dimensions.nx != sizeof...(Coordinates) || dimensions.ny != 1)
    {
        throw std::invalid_argument("scalar evaluation requires matching coordinates and one output component");
    }
    return function(*model.native, values..., alglib::xdefault);
}

Array evaluate(Model &model, Array point)
{
    real_1d_array result;
    alglib::idwcalc(*model.native, real_vector(point, model.native->c_ptr()->nx), result);
    return to_ruby(result);
}

Array evaluate_buffer(Model &model, Array point, Array output)
{
    real_1d_array result;
    alglib::idwcalcbuf(*model.native, real_vector(point, model.native->c_ptr()->nx), result);
    return write_vector_buffer(output, result);
}

Array evaluate_threadsafe(const Model &model, CalculationBuffer &buffer, Array point, Array output)
{
    if (buffer.owner != model.native)
    {
        throw std::invalid_argument("calculation buffer belongs to a different IDW model");
    }
    real_1d_array result;
    alglib::idwtscalcbuf(*model.native, buffer.native, real_vector(point, model.native->c_ptr()->nx), result);
    return write_vector_buffer(output, result);
}

Array evaluate_grid(const Model &model, Array x, Array y, Length nx, Length ny, std::optional<Array> flags)
{
    const auto &dimensions = *model.native->c_ptr();
    if (dimensions.nx != 2)
    {
        throw std::invalid_argument("grid evaluation requires a model with two input coordinates");
    }
    const auto n = nx.value_or(x.size());
    const auto m = ny.value_or(y.size());
    if (n <= 0 || m <= 0)
    {
        throw std::invalid_argument("each grid axis must contain at least one node");
    }
    if (n > element_limit / m / dimensions.ny)
    {
        throw std::range_error("IDW grid size exceeds the native storage range");
    }
    const auto xx = real_vector(x, n);
    const auto yy = real_vector(y, m);
    real_1d_array result;
    if (flags)
    {
        const auto active = boolean_vector(*flags, n * m);
        alglib::idwgridcalc2vsubset(*model.native, xx, n, yy, m, active, result);
    }
    else
    {
        alglib::idwgridcalc2v(*model.native, xx, n, yy, m, result);
    }
    return to_ruby(result);
}

Array grid(const Model &model, Array x, Array y, Length nx, Length ny)
{
    return evaluate_grid(model, x, y, nx, ny, std::nullopt);
}

Array grid_subset(const Model &model, Array x, Array y, Array active, Length nx, Length ny)
{
    return evaluate_grid(model, x, y, nx, ny, active);
}

std::string serialize(const Model &model)
{
    std::string text;
    alglib::idwserialize(*model.native, text);
    return text;
}

Model unserialize(const std::string &text)
{
    Model model;
    alglib::idwunserialize(text, *model.native);
    const auto &dimensions = *model.native->c_ptr();
    check_dimensions(dimensions.nx, dimensions.ny);
    return model;
}
}

void bind_inverse_distance_weighting(Module raw)
{
    define_class_under<Builder>(raw, "IDWBuilder");
    define_class_under<Model>(raw, "IDWModel").define_method("call", &evaluate, Arg("point"));
    define_class_under<CalculationBuffer>(raw, "IDWCalcBuffer");
    define_class_under<idwreport>(raw, "IDWReport")
        .define_method("rmserror", [](const idwreport &report) { return report.rmserror; })
        .define_method("success?", [](const idwreport &report) { return std::isfinite(report.rmserror); })
        .define_method("avgerror", [](const idwreport &report) { return report.avgerror; })
        .define_method("maxerror", [](const idwreport &report) { return report.maxerror; })
        .define_method("r2", [](const idwreport &report) { return report.r2; });

    const Arg state("state"), model("model"), point("point"), output("output"), x("x"), y("y");
    raw.define_module_function("idwbuildercreate", &create, Arg("nx"), Arg("ny") = ae_int_t{1})
       .define_module_function("idwbuildersetnlayers", &configure<alglib::idwbuildersetnlayers, ae_int_t>, state, Arg("layers"))
       .define_module_function("idwbuildersetpoints", &set_points, state, Arg("points"), Arg("n") = Length{})
       .define_module_function("idwbuildersetalgomstab", &configure<alglib::idwbuildersetalgomstab, double>, state, Arg("radius"))
       .define_module_function("idwbuildersetalgotextbookshepard", &configure<alglib::idwbuildersetalgotextbookshepard, double>, state, Arg("power"))
       .define_module_function("idwbuildersetalgotextbookmodshepard", &configure<alglib::idwbuildersetalgotextbookmodshepard, double>,
                               state, Arg("radius"))
       .define_module_function("idwbuildersetuserterm", &configure<alglib::idwbuildersetuserterm, double>, state, Arg("value"))
       .define_module_function("idwbuildersetconstterm", &configure<alglib::idwbuildersetconstterm>, state)
       .define_module_function("idwbuildersetzeroterm", &configure<alglib::idwbuildersetzeroterm>, state)
       .define_module_function("idwfit", &fit, state)
       .define_module_function("idwpeekprogress", &progress, state)
       .define_module_function("idwcreatecalcbuffer", &create_buffer, model)
       .define_module_function("idwcalc", &evaluate, model, point)
       .define_module_function("idwcalcbuf", &evaluate_buffer, model, point, output)
       .define_module_function("idwtscalcbuf", &evaluate_threadsafe, model, Arg("buffer"), point, output)
       .define_module_function("idwcalc1", &evaluate_scalar<alglib::idwcalc1, double>, model, Arg("x"))
       .define_module_function("idwcalc2", &evaluate_scalar<alglib::idwcalc2, double, double>, model, Arg("x0"), Arg("x1"))
       .define_module_function("idwcalc3", &evaluate_scalar<alglib::idwcalc3, double, double, double>,
                               model, Arg("x0"), Arg("x1"), Arg("x2"))
       .define_module_function("idwgridcalc2v", &grid, model, x, y, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("idwgridcalc2vsubset", &grid_subset, model, x, y, Arg("active"), Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("idwserialize", &serialize, model)
       .define_module_function("idwunserialize", &unserialize, Arg("text"));
}
}
