#include "bindings.hpp"
#include "linear_algebra/sparse/sparse_inputs.hpp"
#include "linear_algebra/sparse/sparse_solution.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::sparsematrix;
using alglib::sparsesolverreport;

template <typename Solve>
Array direct_result(Solve solve)
{
    real_1d_array values;
    sparsesolverreport report;
    *report.c_ptr() = {};
    try
    {
        solve(values, report);
    }
    catch (const alglib::ap_error &error)
    {
        if (error.msg != "SparseTRSV: overflow or division by exact zero") throw;
        report.terminationtype = nonfinite_termination;
    }
    return sparse_solution(values, std::move(report));
}

template <void (*function)(const sparsematrix &, bool, const real_1d_array &, real_1d_array &,
                          sparsesolverreport &, alglib::xparams)>
Array solve_spd(const sparsematrix &matrix, bool upper, Array rhs)
{
    const auto input = real_vector(rhs, alglib::sparsegetnrows(matrix));
    return direct_result([&](auto &values, auto &report) {
        function(matrix, upper, input, values, report, alglib::xdefault);
    });
}

Array solve(const sparsematrix &matrix, Array rhs, ae_int_t solver_type)
{
    const auto input = real_vector(rhs, alglib::sparsegetnrows(matrix));
    return direct_result([&](auto &values, auto &report) {
        alglib::sparsesolve(matrix, input, solver_type, values, report);
    });
}

Array regularized_least_squares(const sparsematrix &matrix, Array rhs, double regularization,
                                ae_int_t solver_type)
{
    const auto input = real_vector(rhs, alglib::sparsegetnrows(matrix));
    return direct_result([&](auto &values, auto &report) {
        alglib::sparsesolvelsreg(matrix, input, regularization, solver_type, values, report);
    });
}

Array solve_lu(const sparsematrix &matrix, Array row_pivots, Array column_pivots, Array rhs)
{
    require_initialized_crs(matrix);
    const auto order = alglib::sparsegetnrows(matrix);
    const auto p = integer_vector(row_pivots, order);
    const auto q = integer_vector(column_pivots, order);
    const auto input = real_vector(rhs, order);
    return direct_result([&](auto &values, auto &report) {
        alglib::sparselusolve(matrix, p, q, input, values, report);
    });
}
}

void bind_sparse_direct_solvers(Module raw)
{
    define_class_under<sparsesolverreport>(raw, "SparseSolverReport")
        .define_method("terminationtype", [](const sparsesolverreport &report) { return report.terminationtype; })
        .define_method("iterationscount", [](const sparsesolverreport &report) { return report.iterationscount; })
        .define_method("nmv", [](const sparsesolverreport &report) { return report.nmv; })
        .define_method("r2", [](const sparsesolverreport &report) { return report.r2; });

    const Arg matrix("matrix"), upper("upper"), rhs("rhs");
    const auto solver_type = Arg("solver_type") = ae_int_t{0};
    raw.define_module_function("sparsesolve", &solve, matrix, rhs, solver_type)
       .define_module_function("sparsesolvelsreg", &regularized_least_squares,
                               matrix, rhs, Arg("regularization"), solver_type)
       .define_module_function("sparselusolve", &solve_lu, matrix, Arg("row_pivots"), Arg("column_pivots"), rhs)
       .define_module_function("sparsespdsolve", &solve_spd<alglib::sparsespdsolve>, matrix, upper, rhs)
       .define_module_function("sparsespdsolvesks", &solve_spd<alglib::sparsespdsolvesks>, matrix, upper, rhs)
       .define_module_function("sparsespdcholeskysolve", &solve_spd<alglib::sparsespdcholeskysolve>, matrix, upper, rhs);
}
}
