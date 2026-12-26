#include "bindings.hpp"
#include "linear_algebra/sparse/sparse_inputs.hpp"
#include "optimization/programs/mathematical_program.hpp"
#include "support/default_parameters.hpp"
#include <cmath>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using mathematical_program::ae_int_t;
using mathematical_program::Length;
using alglib::sparsematrix;
using alglib::lptestproblem;

lptestproblem create(ae_int_t n, std::optional<double> target)
{
    if (n < 1 || n >= mathematical_program::element_limit || (target && !std::isfinite(*target)))
    {
        throw std::invalid_argument("invalid linear test problem dimension or target");
    }
    lptestproblem result;
    alglib::lptestproblemcreate(n, target.has_value(), target.value_or(0.0), result);
    return result;
}

template <auto function>
void set_vector(lptestproblem &problem, Array input)
{
    function(problem, real_vector(input, alglib::lptestproblemgetn(problem)), alglib::xdefault);
}

void set_bounds(lptestproblem &problem, Array lower, Array upper)
{
    const auto n = alglib::lptestproblemgetn(problem);
    alglib::lptestproblemsetbc(problem, real_vector(lower, n), real_vector(upper, n));
}

void set_linear_constraints(lptestproblem &problem, const sparsematrix &matrix, Array lower, Array upper, Length count)
{
    const auto m = count.value_or(alglib::sparsegetnrows(matrix));
    if (m > 0)
    {
        require_initialized_crs(matrix);
    }
    alglib::lptestproblemsetlc2(problem, matrix, real_vector(lower, m), real_vector(upper, m), m);
}

std::string serialize(const lptestproblem &problem)
{
    std::string data;
    alglib::lptestproblemserialize(problem, data);
    return data;
}

lptestproblem unserialize(const std::string &text)
{
    lptestproblem result;
    alglib::lptestproblemunserialize(text, result);
    return result;
}
}

void bind_linear_test_problem(Module raw)
{
    define_class_under<lptestproblem>(raw, "LPTestProblem");
    const Arg problem("problem"), lower("lower"), upper("upper");
    raw.define_module_function("lptestproblemcreate", &create, Arg("n"), Arg("target") = std::optional<double>{})
       .define_module_function("lptestproblemhasknowntarget", with_default_parameters<alglib::lptestproblemhasknowntarget>(), problem)
       .define_module_function("lptestproblemgettargetf", with_default_parameters<alglib::lptestproblemgettargetf>(), problem)
       .define_module_function("lptestproblemgetn", with_default_parameters<alglib::lptestproblemgetn>(), problem)
       .define_module_function("lptestproblemgetm", with_default_parameters<alglib::lptestproblemgetm>(), problem)
       .define_module_function("lptestproblemsetscale", &set_vector<alglib::lptestproblemsetscale>, problem, Arg("scale"))
       .define_module_function("lptestproblemsetcost", &set_vector<alglib::lptestproblemsetcost>, problem, Arg("cost"))
       .define_module_function("lptestproblemsetbc", &set_bounds, problem, lower, upper)
       .define_module_function("lptestproblemsetlc2", &set_linear_constraints, problem, Arg("matrix"), lower, upper,
                               Arg("count") = Length{})
       .define_module_function("lptestproblemserialize", &serialize, problem)
       .define_module_function("lptestproblemunserialize", &unserialize, Arg("text"));
}
}
