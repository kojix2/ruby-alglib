#include "bindings.hpp"
#include "interpolation/rbf/rbf_model.hpp"
#include "support/arrays.hpp"
#include <initializer_list>
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::real_2d_array;
using Length = std::optional<ae_int_t>;

ae_int_t check_grid(const RBFModel &model, std::initializer_list<ae_int_t> axes, ae_int_t output_width = sizeof(double))
{
    model.require_available();
    const auto &state = *model.native->c_ptr();
    if (state.nx != axes.size())
    {
        throw std::invalid_argument("the model input dimension must match the grid dimension");
    }
    constexpr auto largest = std::numeric_limits<ae_int_t>::max();
    const auto limit = (largest - 64) / output_width / state.ny;
    ae_int_t nodes = 1;
    for (const auto count : axes)
    {
        if (count <= 0)
        {
            throw std::invalid_argument("each grid axis must contain at least one node");
        }
        if (nodes > limit / count)
        {
            throw std::range_error("RBF grid size exceeds the native storage range");
        }
        nodes *= count;
    }
    return nodes;
}

Array grid_scalar(RBFModel &model, Array x, Array y, Length nx, Length ny)
{
    const auto n = nx.value_or(x.size());
    const auto m = ny.value_or(y.size());
    check_grid(model, {n, m}, sizeof(double) + 64);
    if (model.native->c_ptr()->ny != 1)
    {
        throw std::invalid_argument("scalar grid evaluation requires one output component");
    }
    real_2d_array values;
    const auto axis_x = real_vector(x, n);
    const auto axis_y = real_vector(y, m);
    model.require_available();
    alglib::rbfgridcalc2(*model.native, axis_x, n, axis_y, m, values);
    return to_ruby(values);
}

Array grid_2d(const RBFModel &model, Array x, Array y, Length nx, Length ny)
{
    const auto n = nx.value_or(x.size());
    const auto m = ny.value_or(y.size());
    check_grid(model, {n, m});
    real_1d_array values;
    const auto axis_x = real_vector(x, n);
    const auto axis_y = real_vector(y, m);
    model.require_available();
    alglib::rbfgridcalc2v(*model.native, axis_x, n, axis_y, m, values);
    return to_ruby(values);
}

Array grid_subset_2d(const RBFModel &model, Array x, Array y, Array active, Length nx, Length ny)
{
    const auto n = nx.value_or(x.size());
    const auto m = ny.value_or(y.size());
    const auto nodes = check_grid(model, {n, m});
    real_1d_array values;
    const auto axis_x = real_vector(x, n);
    const auto axis_y = real_vector(y, m);
    const auto subset = boolean_vector(active, nodes);
    model.require_available();
    alglib::rbfgridcalc2vsubset(*model.native, axis_x, n, axis_y, m,
                               subset, values);
    return to_ruby(values);
}

Array grid_3d(const RBFModel &model, Array x, Array y, Array z, Length nx, Length ny, Length nz)
{
    const auto n = nx.value_or(x.size());
    const auto m = ny.value_or(y.size());
    const auto l = nz.value_or(z.size());
    check_grid(model, {n, m, l});
    real_1d_array values;
    const auto axis_x = real_vector(x, n);
    const auto axis_y = real_vector(y, m);
    const auto axis_z = real_vector(z, l);
    model.require_available();
    alglib::rbfgridcalc3v(*model.native, axis_x, n, axis_y, m, axis_z, l, values);
    return to_ruby(values);
}

Array grid_subset_3d(const RBFModel &model, Array x, Array y, Array z, Array active, Length nx, Length ny, Length nz)
{
    const auto n = nx.value_or(x.size());
    const auto m = ny.value_or(y.size());
    const auto l = nz.value_or(z.size());
    const auto nodes = check_grid(model, {n, m, l});
    real_1d_array values;
    const auto axis_x = real_vector(x, n);
    const auto axis_y = real_vector(y, m);
    const auto axis_z = real_vector(z, l);
    const auto subset = boolean_vector(active, nodes);
    model.require_available();
    alglib::rbfgridcalc3vsubset(*model.native, axis_x, n, axis_y, m,
                               axis_z, l, subset, values);
    return to_ruby(values);
}
}

void bind_rbf_grids(Module raw)
{
    const Arg model("model"), x("x"), y("y"), z("z"), active("active");
    raw.define_module_function("rbfgridcalc2", &grid_scalar, model, x, y, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("rbfgridcalc2v", &grid_2d, model, x, y, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("rbfgridcalc2vsubset", &grid_subset_2d, model, x, y, active, Arg("nx") = Length{}, Arg("ny") = Length{})
       .define_module_function("rbfgridcalc3v", &grid_3d, model, x, y, z,
                               Arg("nx") = Length{}, Arg("ny") = Length{}, Arg("nz") = Length{})
       .define_module_function("rbfgridcalc3vsubset", &grid_subset_3d, model, x, y, z, active,
                               Arg("nx") = Length{}, Arg("ny") = Length{}, Arg("nz") = Length{});
}
}
