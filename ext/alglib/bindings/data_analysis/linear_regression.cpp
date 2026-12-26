#include "bindings.hpp"
#include "support/numerical_results.hpp"
#include <limits>
#include "dataanalysis.h"
#include "support/arrays.hpp"
#include <cmath>
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::linearmodel;
using alglib::lrreport;
using alglib::real_1d_array;
using alglib::real_2d_array;
using Length = std::optional<ae_int_t>;

struct LinearModel
{
    linearmodel native;
    ae_int_t variables;
};

struct TrainingSet
{
    real_2d_array data;
    ae_int_t n;
    ae_int_t variables;
};

TrainingSet read_training_set(Array samples, Length count, Length variables)
{
    Length columns;
    if (variables)
    {
        if (*variables < 1 || *variables > std::numeric_limits<ae_int_t>::max() - 2)
        {
            throw std::invalid_argument("invalid number of regression features");
        }
        columns = *variables + 1;
    }
    const auto data = real_matrix(samples, count, columns);
    const auto features = variables.value_or(data.cols() - 1);
    const auto rows = count.value_or(data.rows());
    if (features < 1 || rows <= features + 1)
    {
        throw std::invalid_argument("linear regression needs at least one feature and more rows than coefficients");
    }
    if (!finite_matrix(data)) throw std::invalid_argument("regression observations must be finite");
    return {data, rows, features};
}

template <typename Fit>
Array build_result(LinearModel &model, Fit fit)
{
    lrreport report;
    report.rmserror = report.avgerror = report.avgrelerror = 0.0;
    report.cvrmserror = report.cvavgerror = report.cvavgrelerror = 0.0;
    try
    {
        fit(report);
        if (std::isfinite(report.rmserror))
        {
            real_1d_array coefficients;
            ae_int_t variables = 0;
            alglib::lrunpack(model.native, coefficients, variables);
            if (!finite_vector(coefficients) || !finite_matrix(report.c))
            {
                report.rmserror = std::numeric_limits<double>::quiet_NaN();
            }
        }
    }
    catch (const alglib::ap_error &error)
    {
        if (error.msg != "SampleMoments: X is not finite vector" &&
            error.msg != "RMatrixSolveLS: B contains infinite or NaN values!") throw;
        report.rmserror = std::numeric_limits<double>::quiet_NaN();
    }
    Array result;
    if (std::isfinite(report.rmserror)) result.push(std::move(model), true);
    else result.push(Object(Qnil));
    result.push(std::move(report), true);
    return result;
}

using Regression = void (*)(const real_2d_array &, ae_int_t, ae_int_t, linearmodel &, lrreport &, alglib::xparams);

template <Regression fit>
Array build(Array samples, Length count, Length variables)
{
    const auto training = read_training_set(samples, count, variables);
    LinearModel model{linearmodel{}, training.variables};
    return build_result(model, [&](auto &report) {
        fit(training.data, training.n, training.variables, model.native, report, alglib::xdefault);
    });
}

using WeightedRegression = void (*)(const real_2d_array &, const real_1d_array &, ae_int_t, ae_int_t,
                                    linearmodel &, lrreport &, alglib::xparams);

template <WeightedRegression fit>
Array build_weighted(Array samples, Array standard_deviations, Length count, Length variables)
{
    const auto training = read_training_set(samples, count, variables);
    if (!count && standard_deviations.size() != training.n)
    {
        throw std::invalid_argument("one standard deviation is required for each training row");
    }
    const auto deviations = real_vector(standard_deviations, training.n);
    LinearModel model{linearmodel{}, training.variables};
    return build_result(model, [&](auto &report) {
        fit(training.data, deviations, training.n, training.variables, model.native, report, alglib::xdefault);
    });
}

LinearModel pack(Array coefficients, Length variables)
{
    const auto count = variables.value_or(coefficients.size() - 1);
    if (count < 0 || count > std::numeric_limits<ae_int_t>::max() - 5)
    {
        throw std::invalid_argument("coefficient array must contain an intercept and the specified slopes");
    }
    LinearModel model{linearmodel{}, count};
    alglib::lrpack(real_vector(coefficients, count + 1), count, model.native);
    return model;
}

Array unpack(const LinearModel &model)
{
    ae_int_t variables = 0;
    real_1d_array coefficients;
    alglib::lrunpack(model.native, coefficients, variables);
    return to_ruby(coefficients, variables + 1);
}

double process(const LinearModel &model, Array features)
{
    const double value = alglib::lrprocess(model.native, real_vector(features, model.variables));
    if (!std::isfinite(value))
    {
        throw Rice::Exception(rb_eFloatDomainError, "linear regression produced a nonfinite prediction");
    }
    return value;
}

template <auto function>
double error(const LinearModel &model, Array samples, Length count)
{
    const auto n = count.value_or(samples.size());
    if (n < 1)
    {
        throw std::invalid_argument("regression errors require at least one observation");
    }
    const auto data = real_matrix(samples, n, model.variables + 1);
    for (ae_int_t i = 0; i < data.rows(); ++i)
    {
        for (ae_int_t j = 0; j < data.cols(); ++j)
        {
            if (!std::isfinite(data[i][j]))
            {
                throw std::invalid_argument("regression observations must be finite");
            }
        }
    }
    return function(model.native, data, n, alglib::xdefault);
}
}

void bind_linear_regression(Module raw)
{
    define_class_under<LinearModel>(raw, "LinearModel").define_method("call", &process, Arg("features"));
    define_class_under<lrreport>(raw, "LRReport")
        .define_method("success?", [](const lrreport &report) { return std::isfinite(report.rmserror); })
        .define_method("c", [](const lrreport &report) { return to_ruby(report.c); })
        .define_method("rmserror", [](const lrreport &report) { return report.rmserror; })
        .define_method("avgerror", [](const lrreport &report) { return report.avgerror; })
        .define_method("avgrelerror", [](const lrreport &report) { return report.avgrelerror; })
        .define_method("cvrmserror", [](const lrreport &report) { return report.cvrmserror; })
        .define_method("cvavgerror", [](const lrreport &report) { return report.cvavgerror; })
        .define_method("cvavgrelerror", [](const lrreport &report) { return report.cvavgrelerror; });

    const Arg model("model"), samples("samples"), deviations("standard_deviations");
    raw.define_module_function("lrbuild", &build<alglib::lrbuild>, samples, Arg("n") = Length{}, Arg("variables") = Length{})
       .define_module_function("lrbuildz", &build<alglib::lrbuildz>, samples, Arg("n") = Length{}, Arg("variables") = Length{})
       .define_module_function("lrbuilds", &build_weighted<alglib::lrbuilds>,
                               samples, deviations, Arg("n") = Length{}, Arg("variables") = Length{})
       .define_module_function("lrbuildzs", &build_weighted<alglib::lrbuildzs>,
                               samples, deviations, Arg("n") = Length{}, Arg("variables") = Length{})
       .define_module_function("lrpack", &pack, Arg("coefficients"), Arg("variables") = Length{})
       .define_module_function("lrunpack", &unpack, model)
       .define_module_function("lrprocess", &process, model, Arg("features"))
       .define_module_function("lrrmserror", &error<alglib::lrrmserror>, model, samples, Arg("n") = Length{})
       .define_module_function("lravgerror", &error<alglib::lravgerror>, model, samples, Arg("n") = Length{})
       .define_module_function("lravgrelerror", &error<alglib::lravgrelerror>, model, samples, Arg("n") = Length{});
}
}
