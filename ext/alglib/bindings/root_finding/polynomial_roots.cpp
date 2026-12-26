#include "bindings.hpp"
#include "support/numerical_results.hpp"
#include "solvers.h"
#include <optional>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using Degree = std::optional<ae_int_t>;

struct PolynomialReport
{
    ae_int_t terminationtype = 1;
    std::optional<double> maxerr;
};

Array polynomial_roots(Array coefficients, Degree degree)
{
    const ae_int_t n = degree.value_or(static_cast<ae_int_t>(coefficients.size()) - 1);
    if (n < 1 || n >= coefficients.size())
    {
        throw std::invalid_argument("expected coefficients from the constant term through a positive degree");
    }
    const auto input = real_vector(coefficients, n + 1);
    if (!finite_vector(input) || input[n] == 0.0)
    {
        throw std::invalid_argument("coefficients must be finite with a nonzero leading coefficient");
    }
    alglib::complex_1d_array roots;
    PolynomialReport report;
    for (ae_int_t i = 0; i < n; ++i)
    {
        if (!std::isfinite(input[i] / input[n]))
        {
            report.terminationtype = nonfinite_termination;
            break;
        }
    }
    if (report.terminationtype > 0)
    {
        alglib::polynomialsolverreport native;
        try
        {
            alglib::polynomialsolve(input, n, roots, native);
            if (std::isfinite(native.maxerr)) report.maxerr = native.maxerr;
        }
        catch (const alglib::ap_error &error)
        {
            if (error.msg != "PolynomialSolve: inernal error - EVD solver failed") throw;
            report.terminationtype = -4;
        }
    }
    return numerical_result(report, finite_vector(roots) && report.maxerr.has_value(), [&] {
        return report.terminationtype > 0 ? Object(to_ruby(roots)) : Object(Qnil);
    });
}
}

void bind_polynomial_roots(Module raw)
{
    define_class_under<PolynomialReport>(raw, "PolynomialSolverReport")
        .define_method("maxerr", [](const PolynomialReport &report) { return report.maxerr; })
        .define_method("terminationtype", [](const PolynomialReport &report) { return report.terminationtype; });
    raw.define_module_function("polynomialsolve", &polynomial_roots, Arg("coefficients"), Arg("degree") = Degree{});
}
}
