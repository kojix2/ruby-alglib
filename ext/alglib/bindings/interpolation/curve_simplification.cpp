#include "bindings.hpp"
#include "interpolation.h"
#include "interpolation/inputs.hpp"
#include <cmath>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::integer_1d_array;
using alglib::real_1d_array;
using alglib::real_2d_array;
using interpolation_inputs::Length;

template <auto fit, typename Limit>
Array simplify_graph(Array x, Array y, Limit limit, Length count)
{
    const auto grid = interpolation_inputs::read_grid(x, y, count);
    for (ae_int_t index = 0; index < grid.size; ++index)
    {
        if (!std::isfinite(grid.x[index]) || !std::isfinite(grid.y[index]))
        {
            throw std::invalid_argument("curve coordinates must be finite");
        }
    }
    real_1d_array x_out, y_out;
    ae_int_t sections = 0;
    fit(grid.x, grid.y, grid.size, limit, x_out, y_out, sections, alglib::xdefault);
    Array result;
    result.push(to_ruby(x_out));
    result.push(to_ruby(y_out));
    result.push(sections);
    return result;
}

Array simplify_parametric(Array points, ae_int_t max_sections, double tolerance, Length count, Length dimension)
{
    if (max_sections < 0 || !std::isfinite(tolerance) || tolerance < 0)
    {
        throw std::invalid_argument("maximum sections and tolerance must be nonnegative and finite");
    }
    const auto n = count.value_or(points.size());
    if (n == 0)
    {
        if (dimension && *dimension < 1)
        {
            throw std::invalid_argument("curve dimension must be positive");
        }
        Array result;
        result.push(Array());
        result.push(Array());
        result.push(0);
        return result;
    }
    if (count && !dimension)
    {
        const Object first(points[0]);
        if (first.rb_type() != RUBY_T_ARRAY)
        {
            throw std::invalid_argument("Row 0 is not an Array");
        }
        dimension = Array(first).size();
    }
    const auto input = dimension ? real_matrix(points, n, *dimension) : real_matrix(points);
    real_2d_array corners;
    integer_1d_array indices;
    ae_int_t sections = 0;
    alglib::parametricrdpfixed(input, n, input.cols(), max_sections, tolerance, corners, indices, sections);
    Array result;
    result.push(to_ruby(corners));
    result.push(to_ruby(indices));
    result.push(sections);
    return result;
}
}

void bind_curve_simplification(Module raw)
{
    const Arg x("x"), y("y");
    raw.define_module_function("lstfitpiecewiselinearrdp", &simplify_graph<alglib::lstfitpiecewiselinearrdp, double>,
                               x, y, Arg("tolerance"), Arg("n") = Length{})
       .define_module_function("lstfitpiecewiselinearrdpfixed", &simplify_graph<alglib::lstfitpiecewiselinearrdpfixed, ae_int_t>,
                               x, y, Arg("max_sections"), Arg("n") = Length{})
       .define_module_function("parametricrdpfixed", &simplify_parametric, Arg("points"),
                               Arg("max_sections") = ae_int_t{0}, Arg("tolerance") = 0.0,
                               Arg("n") = Length{}, Arg("dimension") = Length{});
}
}
