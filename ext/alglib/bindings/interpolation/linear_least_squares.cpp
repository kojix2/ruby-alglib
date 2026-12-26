#include "bindings.hpp"
#include "interpolation.h"
#include "interpolation/inputs.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::lsfitreport;
using alglib::real_1d_array;
using alglib::real_2d_array;
using interpolation_inputs::Length;

struct Observations
{
    real_2d_array design;
    real_1d_array values;
};

Observations read_observations(Array y, Array design, Length n, Length m)
{
    if (!n && y.size() != design.size())
    {
        throw std::invalid_argument("one observed value is required for each design row");
    }
    Observations observations{real_matrix(design, n, m), real_vector(y, n.value_or(y.size()))};
    if (observations.design.rows() < 1 || observations.design.cols() < 1)
    {
        throw std::invalid_argument("the design matrix must have at least one row and column");
    }
    return observations;
}

real_1d_array read_fit_weights(Array weights, ae_int_t count, Length n)
{
    if (!n && weights.size() != count)
    {
        throw std::invalid_argument("one weight is required for each observed value");
    }
    return real_vector(weights, count);
}

Array fit_result(const real_1d_array &coefficients, lsfitreport &report)
{
    Array result;
    result.push(to_ruby(coefficients));
    result.push(std::move(report), true);
    return result;
}

Array linear(Array values, Array design, Length n, Length m)
{
    const auto [matrix, y] = read_observations(values, design, n, m);
    real_1d_array coefficients;
    lsfitreport report;
    alglib::lsfitlinear(y, matrix, matrix.rows(), matrix.cols(), coefficients, report);
    return fit_result(coefficients, report);
}

Array weighted(Array values, Array weights, Array design, Length n, Length m)
{
    const auto [matrix, y] = read_observations(values, design, n, m);
    const auto importance = read_fit_weights(weights, matrix.rows(), n);
    real_1d_array coefficients;
    lsfitreport report;
    alglib::lsfitlinearw(y, importance, matrix, matrix.rows(), matrix.cols(), coefficients, report);
    return fit_result(coefficients, report);
}

Array constrained(Array values, Array design, Array constraints, Length n, Length m, Length k)
{
    const auto [matrix, y] = read_observations(values, design, n, m);
    const auto count = k.value_or(constraints.size());
    const auto equations = real_matrix(constraints, count, matrix.cols() + 1);
    real_1d_array coefficients;
    lsfitreport report;
    alglib::lsfitlinearc(y, matrix, equations, matrix.rows(), matrix.cols(), count, coefficients, report);
    return fit_result(coefficients, report);
}

Array weighted_constrained(Array values, Array weights, Array design, Array constraints, Length n, Length m, Length k)
{
    const auto [matrix, y] = read_observations(values, design, n, m);
    const auto importance = read_fit_weights(weights, matrix.rows(), n);
    const auto count = k.value_or(constraints.size());
    const auto equations = real_matrix(constraints, count, matrix.cols() + 1);
    real_1d_array coefficients;
    lsfitreport report;
    alglib::lsfitlinearwc(y, importance, matrix, equations, matrix.rows(), matrix.cols(), count, coefficients, report);
    return fit_result(coefficients, report);
}
}

void bind_linear_least_squares(Module raw)
{
    interpolation_inputs::define_fit_report<lsfitreport>(raw, "LSFitReport")
        .define_method("iterationscount", [](const lsfitreport &report) { return report.iterationscount; })
        .define_method("varidx", [](const lsfitreport &report) { return report.varidx; })
        .define_method("wrmserror", [](const lsfitreport &report) { return report.wrmserror; })
        .define_method("covpar", [](const lsfitreport &report) { return to_ruby(report.covpar); })
        .define_method("errpar", [](const lsfitreport &report) { return to_ruby(report.errpar); })
        .define_method("errcurve", [](const lsfitreport &report) { return to_ruby(report.errcurve); })
        .define_method("noise", [](const lsfitreport &report) { return to_ruby(report.noise); })
        .define_method("r2", [](const lsfitreport &report) { return report.r2; });

    const Arg y("y"), weights("weights"), design("design"), constraints("constraints");
    raw.define_module_function("lsfitlinear", &linear, y, design, Arg("n") = Length{}, Arg("m") = Length{})
       .define_module_function("lsfitlinearw", &weighted, y, weights, design, Arg("n") = Length{}, Arg("m") = Length{})
       .define_module_function("lsfitlinearc", &constrained,
                               y, design, constraints, Arg("n") = Length{}, Arg("m") = Length{}, Arg("k") = Length{})
       .define_module_function("lsfitlinearwc", &weighted_constrained,
                               y, weights, design, constraints, Arg("n") = Length{}, Arg("m") = Length{}, Arg("k") = Length{});
}
}
