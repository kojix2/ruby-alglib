#include "bindings.hpp"
#include "support/numerical_results.hpp"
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
using alglib::logitmodel;
using alglib::mnlreport;
using alglib::real_1d_array;
using alglib::real_2d_array;
using Length = std::optional<ae_int_t>;

struct LogitModel
{
    logitmodel native;
    ae_int_t variables;
    ae_int_t classes;
};

constexpr auto element_limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));

bool validate_observations(const real_2d_array &data, ae_int_t variables, ae_int_t classes)
{
    for (ae_int_t row = 0; row < data.rows(); ++row)
    {
        for (ae_int_t column = 0; column < variables; ++column)
        {
            if (!std::isfinite(data[row][column]))
            {
                throw std::invalid_argument("logit model features must be finite");
            }
        }
        const auto label = std::floor(data[row][variables] + 0.5);
        if (!(label >= 0.0 && static_cast<long double>(label) < static_cast<long double>(classes)))
        {
            return false;
        }
    }
    return true;
}

void check_model_size(ae_int_t variables, ae_int_t classes)
{
    if (variables < 1 || classes < 2)
    {
        throw std::invalid_argument("logit model requires at least one feature and two classes");
    }
    if (variables >= element_limit || classes > element_limit - 5 ||
        variables + 1 > (element_limit - 5 - classes) / (classes - 1))
    {
        throw std::range_error("logit model exceeds the native storage range");
    }
}

Array train(Array samples, ae_int_t classes, Length count, Length variables)
{
    if (variables && *variables >= element_limit)
    {
        throw std::range_error("feature count exceeds the native storage range");
    }
    const Length columns = variables && *variables >= 0 ? Length{*variables + 1} : Length{};
    const auto data = real_matrix(samples, count, columns);
    const auto n = count.value_or(data.rows());
    const auto features = variables.value_or(data.cols() - 1);
    LogitModel model{logitmodel{}, features, classes};
    mnlreport report;
    *report.c_ptr() = {};
    ae_int_t info = -1;
    if (features >= 1 && n > features + 1 && classes >= 2)
    {
        check_model_size(features, classes);
        const auto parameter_count = (features + 1) * classes;
        if (parameter_count > element_limit / 4 / parameter_count)
        {
            throw std::range_error("logit model training matrix exceeds the native storage range");
        }
        if (validate_observations(data, features, classes))
        {
            try
            {
                alglib::mnltrainh(data, n, features, classes, info, model.native, report);
                if (info > 0)
                {
                    real_2d_array coefficients;
                    ae_int_t nv = 0, nc = 0;
                    alglib::mnlunpack(model.native, coefficients, nv, nc);
                    if (!finite_matrix(coefficients)) info = nonfinite_termination;
                }
            }
            catch (const alglib::ap_error &error)
            {
                if (error.msg != "SPDMatrixCholesky: A contains infinite or NaN values!") throw;
                info = nonfinite_termination;
            }
        }
        else
        {
            info = -2;
        }
    }
    Array result;
    result.push(info);
    if (info > 0)
    {
        result.push(std::move(model), true);
    }
    else
    {
        result.push(Object(Qnil));
    }
    result.push(std::move(report), true);
    return result;
}

LogitModel pack(Array input, Length variables, Length classes)
{
    if ((variables && (*variables < 1 || *variables >= element_limit)) || (classes && *classes < 2))
    {
        throw std::invalid_argument("invalid logit coefficient dimensions");
    }
    const Length rows = classes ? Length{*classes - 1} : Length{};
    const Length columns = variables ? Length{*variables + 1} : Length{};
    const auto coefficients = real_matrix(input, rows, columns);
    const auto features = variables.value_or(coefficients.cols() - 1);
    const auto output_count = classes.value_or(coefficients.rows() + 1);
    check_model_size(features, output_count);
    for (ae_int_t i = 0; i < coefficients.rows(); ++i)
    {
        for (ae_int_t j = 0; j < coefficients.cols(); ++j)
        {
            if (!std::isfinite(coefficients[i][j]))
            {
                throw std::invalid_argument("logit coefficients must be finite");
            }
        }
    }
    LogitModel model{logitmodel{}, features, output_count};
    alglib::mnlpack(coefficients, features, output_count, model.native);
    return model;
}

Array unpack(const LogitModel &model)
{
    ae_int_t features = 0, classes = 0;
    real_2d_array coefficients;
    alglib::mnlunpack(model.native, coefficients, features, classes);
    Array result;
    result.push(to_ruby(coefficients));
    result.push(features);
    result.push(classes);
    return result;
}

Array probabilities(LogitModel &model, Array features, std::optional<Array> output)
{
    real_1d_array result;
    alglib::mnlprocess(model.native, real_vector(features, model.variables), result);
    return output ? write_vector_buffer(*output, result) : to_ruby(result);
}

Array probabilities_fresh(LogitModel &model, Array features)
{
    real_1d_array result;
    alglib::mnlprocessi(model.native, real_vector(features, model.variables), result);
    return to_ruby(result);
}

template <auto measure>
auto error(LogitModel &model, Array samples, Length count)
{
    const auto n = count.value_or(samples.size());
    if (n < 1)
    {
        throw std::invalid_argument("classification errors require at least one observation");
    }
    const auto data = real_matrix(samples, n, model.variables + 1);
    if (!validate_observations(data, model.variables, model.classes))
    {
        throw std::invalid_argument("class label is outside the model's range");
    }
    return measure(model.native, data, n, alglib::xdefault);
}
}

void bind_multinomial_logit(Module raw)
{
    define_class_under<LogitModel>(raw, "LogitModel").define_method("call", &probabilities_fresh, Arg("features"));
    define_class_under<mnlreport>(raw, "MNLReport")
        .define_method("ngrad", [](const mnlreport &report) { return report.ngrad; })
        .define_method("nhess", [](const mnlreport &report) { return report.nhess; });

    const Arg model("model"), samples("samples"), features("features");
    raw.define_module_function("mnltrainh", &train,
                               samples, Arg("classes"), Arg("n") = Length{}, Arg("variables") = Length{})
       .define_module_function("mnlpack", &pack, Arg("coefficients"), Arg("variables") = Length{}, Arg("classes") = Length{})
       .define_module_function("mnlunpack", &unpack, model)
       .define_module_function("mnlprocess", &probabilities, model, features, Arg("output") = std::optional<Array>{})
       .define_module_function("mnlprocessi", &probabilities_fresh, model, features)
       .define_module_function("mnlavgce", &error<alglib::mnlavgce>, model, samples, Arg("n") = Length{})
       .define_module_function("mnlrelclserror", &error<alglib::mnlrelclserror>, model, samples, Arg("n") = Length{})
       .define_module_function("mnlclserror", &error<alglib::mnlclserror>, model, samples, Arg("n") = Length{})
       .define_module_function("mnlrmserror", &error<alglib::mnlrmserror>, model, samples, Arg("n") = Length{})
       .define_module_function("mnlavgerror", &error<alglib::mnlavgerror>, model, samples, Arg("n") = Length{})
       .define_module_function("mnlavgrelerror", &error<alglib::mnlavgrelerror>, model, samples, Arg("n") = Length{});
}
}
