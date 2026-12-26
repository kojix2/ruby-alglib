#include "bindings.hpp"
#include "linear_algebra/sparse/sparse_inputs.hpp"
#include "optimization.h"
#include "support/arrays.hpp"
#include "support/default_parameters.hpp"
#include <cmath>
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::qpxproblem;
using alglib::real_1d_array;
using alglib::sparsematrix;
using Length = std::optional<ae_int_t>;

qpxproblem create(ae_int_t n)
{
    constexpr auto limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));
    if (n >= limit)
    {
        throw std::range_error("quadratic problem dimension exceeds native storage");
    }
    qpxproblem result;
    alglib::qpxproblemcreate(n, result);
    return result;
}

template <auto setter>
void set_vector(qpxproblem &problem, Array values)
{
    setter(problem, real_vector(values, alglib::qpxproblemgetn(problem)), alglib::xdefault);
}

template <auto getter>
Array get_vector(qpxproblem &problem)
{
    real_1d_array values;
    getter(problem, values, alglib::xdefault);
    return to_ruby(values);
}

void check_bounds(double lower, double upper)
{
    const auto infinity = std::numeric_limits<double>::infinity();
    if (!(lower < infinity && upper > -infinity))
    {
        throw std::invalid_argument("lower bounds may be finite or -Infinity and upper bounds finite or +Infinity");
    }
}

void check_coefficients(const sparsematrix &matrix, ae_int_t rows, ae_int_t columns, std::optional<bool> upper = {})
{
    if (alglib::sparsegetnrows(matrix) != rows || alglib::sparsegetncols(matrix) != columns)
    {
        throw std::invalid_argument("constraint or objective matrix dimensions differ from the quadratic problem");
    }
    require_initialized_crs(matrix);
    ae_int_t cursor1 = 0, cursor2 = 0, row, column;
    double value;
    while (alglib::sparseenumerate(matrix, cursor1, cursor2, row, column, value))
    {
        if ((!upper || (*upper ? row <= column : row >= column)) && !std::isfinite(value))
        {
            throw std::invalid_argument("quadratic problem coefficients must be finite");
        }
    }
}

void set_quadratic(qpxproblem &problem, const sparsematrix &matrix, bool upper)
{
    const auto n = alglib::qpxproblemgetn(problem);
    check_coefficients(matrix, n, n, upper);
    if (alglib::sparseiscrs(matrix))
    {
        alglib::qpxproblemsetquadraticterm(problem, matrix, upper);
    }
    else
    {
        sparsematrix crs;
        alglib::sparsecopytocrs(matrix, crs);
        alglib::qpxproblemsetquadraticterm(problem, crs, upper);
    }
}

Array get_quadratic(qpxproblem &problem)
{
    sparsematrix matrix;
    bool upper;
    alglib::qpxproblemgetquadraticterm(problem, matrix, upper);
    Array result;
    result.push(std::move(matrix), true);
    result.push(upper);
    return result;
}

void set_bounds(qpxproblem &problem, Array lower, Array upper)
{
    const auto n = alglib::qpxproblemgetn(problem);
    const auto lo = real_vector(lower, n);
    const auto hi = real_vector(upper, n);
    for (ae_int_t i = 0; i < n; ++i)
    {
        check_bounds(lo[i], hi[i]);
    }
    alglib::qpxproblemsetbc(problem, lo, hi);
}

Array get_bounds(qpxproblem &problem)
{
    real_1d_array lower, upper;
    alglib::qpxproblemgetbc(problem, lower, upper);
    Array result;
    result.push(to_ruby(lower));
    result.push(to_ruby(upper));
    return result;
}

void set_linear_constraints(qpxproblem &problem, const sparsematrix &matrix, Array lower, Array upper, Length count)
{
    const auto m = count.value_or(alglib::sparsegetnrows(matrix));
    if (m < 0)
    {
        throw std::invalid_argument("constraint count cannot be negative");
    }
    const auto lo = real_vector(lower, m);
    const auto hi = real_vector(upper, m);
    if (m > 0)
    {
        check_coefficients(matrix, m, alglib::qpxproblemgetn(problem));
        for (ae_int_t i = 0; i < m; ++i)
        {
            check_bounds(lo[i], hi[i]);
        }
    }
    alglib::qpxproblemsetlc2(problem, matrix, lo, hi, m);
}

Array get_linear_constraints(qpxproblem &problem)
{
    sparsematrix matrix;
    real_1d_array lower, upper;
    ae_int_t m;
    alglib::qpxproblemgetlc2(problem, matrix, lower, upper, m);
    Array result;
    result.push(std::move(matrix), true);
    result.push(to_ruby(lower));
    result.push(to_ruby(upper));
    result.push(m);
    return result;
}

void add_quadratic_constraint(qpxproblem &problem, const sparsematrix &matrix, bool upper, Array linear,
                              double lower, double upper_bound, bool apply_origin)
{
    const auto n = alglib::qpxproblemgetn(problem);
    check_coefficients(matrix, n, n, upper);
    check_bounds(lower, upper_bound);
    alglib::qpxproblemaddqc2(problem, matrix, upper, real_vector(linear, n), lower, upper_bound, apply_origin);
}

Array get_quadratic_constraint(qpxproblem &problem, ae_int_t index)
{
    sparsematrix matrix;
    real_1d_array linear;
    double lower, upper_bound;
    bool upper, apply_origin;
    alglib::qpxproblemgetqc2i(problem, index, matrix, upper, linear, lower, upper_bound, apply_origin);
    Array result;
    result.push(std::move(matrix), true);
    result.push(upper);
    result.push(to_ruby(linear));
    result.push(lower);
    result.push(upper_bound);
    result.push(apply_origin);
    return result;
}
}

void bind_qpx_problem(Module raw)
{
    define_class_under<qpxproblem>(raw, "QPXProblem");
    const Arg problem("problem"), matrix("matrix"), upper("upper"), values("values"), lo("lower_bound"), hi("upper_bound");
    raw.define_module_function("qpxproblemcreate", &create, Arg("n"))
       .define_module_function("qpxproblemsetinitialpoint", &set_vector<alglib::qpxproblemsetinitialpoint>, problem, values)
       .define_module_function("qpxproblemsetscale", &set_vector<alglib::qpxproblemsetscale>, problem, values)
       .define_module_function("qpxproblemsetorigin", &set_vector<alglib::qpxproblemsetorigin>, problem, values)
       .define_module_function("qpxproblemsetlinearterm", &set_vector<alglib::qpxproblemsetlinearterm>, problem, values)
       .define_module_function("qpxproblemsetquadraticterm", &set_quadratic, problem, matrix, upper)
       .define_module_function("qpxproblemsetbc", &set_bounds, problem, lo, hi)
       .define_module_function("qpxproblemsetlc2", &set_linear_constraints, problem, matrix, lo, hi, Arg("m") = Length{})
       .define_module_function("qpxproblemaddqc2", &add_quadratic_constraint, problem, matrix, upper, Arg("linear_term"),
                               lo, hi, Arg("apply_origin") = false)
       .define_module_function("qpxproblemisquadraticobjective", with_default_parameters<alglib::qpxproblemisquadraticobjective>(), problem)
       .define_module_function("qpxproblemgetn", with_default_parameters<alglib::qpxproblemgetn>(), problem)
       .define_module_function("qpxproblemgetmlc", with_default_parameters<alglib::qpxproblemgetmlc>(), problem)
       .define_module_function("qpxproblemgetmqc", with_default_parameters<alglib::qpxproblemgetmqc>(), problem)
       .define_module_function("qpxproblemgetmcc", with_default_parameters<alglib::qpxproblemgetmcc>(), problem)
       .define_module_function("qpxproblemgettotalconstraints", with_default_parameters<alglib::qpxproblemgettotalconstraints>(), problem)
       .define_module_function("qpxproblemgetinitialpoint", &get_vector<alglib::qpxproblemgetinitialpoint>, problem)
       .define_module_function("qpxproblemgetscale", &get_vector<alglib::qpxproblemgetscale>, problem)
       .define_module_function("qpxproblemgetorigin", &get_vector<alglib::qpxproblemgetorigin>, problem)
       .define_module_function("qpxproblemgetlinearterm", &get_vector<alglib::qpxproblemgetlinearterm>, problem)
       .define_module_function("qpxproblemhasinitialpoint", with_default_parameters<alglib::qpxproblemhasinitialpoint>(), problem)
       .define_module_function("qpxproblemhasscale", with_default_parameters<alglib::qpxproblemhasscale>(), problem)
       .define_module_function("qpxproblemhasorigin", with_default_parameters<alglib::qpxproblemhasorigin>(), problem)
       .define_module_function("qpxproblemhasquadraticterm", with_default_parameters<alglib::qpxproblemhasquadraticterm>(), problem)
       .define_module_function("qpxproblemgetquadraticterm", &get_quadratic, problem)
       .define_module_function("qpxproblemgetbc", &get_bounds, problem)
       .define_module_function("qpxproblemgetlc2", &get_linear_constraints, problem)
       .define_module_function("qpxproblemgetqc2i", &get_quadratic_constraint, problem, Arg("index"));
}
}
