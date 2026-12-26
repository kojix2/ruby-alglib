#include "bindings.hpp"
#include "support/arrays.hpp"
#include "solvers.h"
#include <optional>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::polynomialsolverreport;
using Degree = std::optional<ae_int_t>;

Array polynomial_roots(Array coefficients, Degree degree)
{
    const ae_int_t n = degree.value_or(static_cast<ae_int_t>(coefficients.size()) - 1);
    if (n < 1 || n >= coefficients.size())
    {
        throw std::invalid_argument("expected coefficients from the constant term through a positive degree");
    }
    const auto input = real_vector(coefficients, n + 1);
    alglib::complex_1d_array roots;
    polynomialsolverreport report;
    alglib::polynomialsolve(input, n, roots, report);
    Array result;
    result.push(to_ruby(roots));
    result.push(std::move(report), true);
    return result;
}
}

void bind_polynomial_roots(Module raw)
{
    define_class_under<polynomialsolverreport>(raw, "PolynomialSolverReport")
        .define_method("maxerr", [](const polynomialsolverreport &report) { return report.maxerr; });
    raw.define_module_function("polynomialsolve", &polynomial_roots, Arg("coefficients"), Arg("degree") = Degree{});
}
}
