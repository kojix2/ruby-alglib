#include "bindings.hpp"
#include "interpolation.h"
#include "interpolation/inputs.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::real_2d_array;
using interpolation_inputs::Length;

real_2d_array read_points(Array points, Length count, Length dimensions)
{
    const auto cloud = real_matrix(points, count, dimensions);
    if (cloud.rows() == 0 || cloud.cols() == 0)
    {
        throw std::invalid_argument("at least one point with a positive dimension is required");
    }
    return cloud;
}

template <typename... Radii>
Array fit_result(const real_1d_array &center, Radii... radii)
{
    Array result;
    result.push(to_ruby(center));
    (result.push(radii), ...);
    return result;
}

template <auto function>
Array fit_single_radius(Array points, Length count, Length dimensions)
{
    const auto cloud = read_points(points, count, dimensions);
    real_1d_array center;
    double radius = 0.0;
    function(cloud, cloud.rows(), cloud.cols(), center, radius, alglib::xdefault);
    return fit_result(center, radius);
}

template <auto function>
Array fit_two_radii(Array points, Length count, Length dimensions)
{
    const auto cloud = read_points(points, count, dimensions);
    real_1d_array center;
    double lower = 0.0, upper = 0.0;
    function(cloud, cloud.rows(), cloud.cols(), center, lower, upper, alglib::xdefault);
    return fit_result(center, lower, upper);
}

Array fit_extended(Array points, ae_int_t problem_type, double epsx, ae_int_t aulits, Length count, Length dimensions)
{
    const auto cloud = read_points(points, count, dimensions);
    real_1d_array center;
    double lower = 0.0, upper = 0.0;
    alglib::fitspherex(cloud, cloud.rows(), cloud.cols(), problem_type, epsx, aulits, center, lower, upper);
    return fit_result(center, lower, upper);
}

Array fit_legacy(Array points, ae_int_t problem_type, double epsx, ae_int_t aulits, double penalty,
                 Length count, Length dimensions)
{
    const auto cloud = read_points(points, count, dimensions);
    real_1d_array center;
    double lower = 0.0, upper = 0.0;
    alglib::nsfitspherex(cloud, cloud.rows(), cloud.cols(), problem_type, epsx, aulits, penalty, center, lower, upper);
    return fit_result(center, lower, upper);
}
}

void bind_sphere_fitting(Module raw)
{
    const Arg points("points"), problem_type("problem_type");
    raw.define_module_function("fitspherels", &fit_single_radius<alglib::fitspherels>,
                               points, Arg("n") = Length{}, Arg("dimensions") = Length{})
       .define_module_function("fitspheremc", &fit_single_radius<alglib::fitspheremc>,
                               points, Arg("n") = Length{}, Arg("dimensions") = Length{})
       .define_module_function("fitspheremi", &fit_single_radius<alglib::fitspheremi>,
                               points, Arg("n") = Length{}, Arg("dimensions") = Length{})
       .define_module_function("fitspheremz", &fit_two_radii<alglib::fitspheremz>,
                               points, Arg("n") = Length{}, Arg("dimensions") = Length{})
       .define_module_function("fitspherex", &fit_extended,
                               points, problem_type, Arg("epsx") = 0.0, Arg("aul_iterations") = ae_int_t{0},
                               Arg("n") = Length{}, Arg("dimensions") = Length{})
       .define_module_function("nsfitspheremcc", &fit_single_radius<alglib::nsfitspheremcc>,
                               points, Arg("n") = Length{}, Arg("dimensions") = Length{})
       .define_module_function("nsfitspheremic", &fit_single_radius<alglib::nsfitspheremic>,
                               points, Arg("n") = Length{}, Arg("dimensions") = Length{})
       .define_module_function("nsfitspheremzc", &fit_two_radii<alglib::nsfitspheremzc>,
                               points, Arg("n") = Length{}, Arg("dimensions") = Length{})
       .define_module_function("nsfitspherex", &fit_legacy,
                               points, problem_type, Arg("epsx") = 0.0, Arg("aul_iterations") = ae_int_t{0},
                               Arg("penalty") = 0.0, Arg("n") = Length{}, Arg("dimensions") = Length{});
}
}
