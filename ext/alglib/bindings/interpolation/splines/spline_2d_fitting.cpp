#include "bindings.hpp"
#include "interpolation/splines/spline_2d.hpp"
#include "interpolation/splines/spline_grids.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::spline2dbuilder;
using alglib::spline2dfitreport;
using interpolation_inputs::Length;
using spline_grids::element_count;

spline2dbuilder create(ae_int_t components)
{
    constexpr auto limit = std::numeric_limits<ae_int_t>::max();
    if (components > limit - 2)
    {
        throw std::range_error("component count exceeds the native integer range");
    }
    spline2dbuilder state;
    alglib::spline2dbuildercreate(components, state);
    return state;
}

void set_points(spline2dbuilder &state, Array data, Length n)
{
    const auto count = n.value_or(data.size());
    const auto width = state.c_ptr()->d + 2;
    const auto points = real_matrix(data, count, width);
    element_count({count, width});
    alglib::spline2dbuildersetpoints(state, points, count);
}

void set_grid(spline2dbuilder &state, ae_int_t nx, ae_int_t ny)
{
    if (nx <= 0 || ny <= 0)
    {
        throw std::invalid_argument("grid dimensions must be positive");
    }
    element_count({std::max<ae_int_t>(nx, 4), std::max<ae_int_t>(ny, 4), state.c_ptr()->d}, 4 * sizeof(double));
    alglib::spline2dbuildersetgrid(state, nx, ny);
}

void set_fast_ddm(spline2dbuilder &state, ae_int_t layers, double penalty)
{
    if (layers == std::numeric_limits<ae_int_t>::min())
    {
        throw std::range_error("layer count exceeds the native integer range");
    }
    alglib::spline2dbuildersetalgofastddm(state, layers, penalty);
}

template <auto function, typename... Args>
void configure(spline2dbuilder &state, Args... args)
{
    function(state, args..., alglib::xdefault);
}

Array fit(spline2dbuilder &state)
{
    Spline2D model;
    spline2dfitreport report;
    alglib::spline2dfit(state, model.native, report);
    model.initialized = true;
    Array result;
    result.push(std::move(model), true);
    result.push(std::move(report), true);
    return result;
}
}

void bind_spline_2d_fitting(Module raw)
{
    define_class_under<spline2dbuilder>(raw, "Spline2DBuilder");
    define_class_under<spline2dfitreport>(raw, "Spline2DFitReport")
        .define_method("rmserror", [](const spline2dfitreport &report) { return report.rmserror; })
        .define_method("avgerror", [](const spline2dfitreport &report) { return report.avgerror; })
        .define_method("maxerror", [](const spline2dfitreport &report) { return report.maxerror; })
        .define_method("r2", [](const spline2dfitreport &report) { return report.r2; });

    const Arg state("state");
    raw.define_module_function("spline2dbuildercreate", &create, Arg("components") = ae_int_t{1})
       .define_module_function("spline2dbuildersetuserterm", &configure<alglib::spline2dbuildersetuserterm, double>, state, Arg("value"))
       .define_module_function("spline2dbuildersetlinterm", &configure<alglib::spline2dbuildersetlinterm>, state)
       .define_module_function("spline2dbuildersetconstterm", &configure<alglib::spline2dbuildersetconstterm>, state)
       .define_module_function("spline2dbuildersetzeroterm", &configure<alglib::spline2dbuildersetzeroterm>, state)
       .define_module_function("spline2dbuildersetpoints", &set_points, state, Arg("points"), Arg("n") = Length{})
       .define_module_function("spline2dbuildersetareaauto", &configure<alglib::spline2dbuildersetareaauto>, state)
       .define_module_function("spline2dbuildersetarea", &configure<alglib::spline2dbuildersetarea, double, double, double, double>,
                               state, Arg("left"), Arg("right"), Arg("bottom"), Arg("top"))
       .define_module_function("spline2dbuildersetgrid", &set_grid, state, Arg("nx"), Arg("ny"))
       .define_module_function("spline2dbuildersetalgofastddm", &set_fast_ddm, state, Arg("layers"), Arg("penalty"))
       .define_module_function("spline2dbuildersetalgoblocklls", &configure<alglib::spline2dbuildersetalgoblocklls, double>,
                               state, Arg("penalty"))
       .define_module_function("spline2dbuildersetalgonaivells", &configure<alglib::spline2dbuildersetalgonaivells, double>,
                               state, Arg("penalty"))
       .define_module_function("spline2dfit", &fit, state);
}
}
