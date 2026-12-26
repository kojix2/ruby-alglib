#include "bindings.hpp"
#include "data_analysis/neural_network/neural_network_trainer.hpp"
#include <cmath>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace neural_network;
using alglib::mlpreport;
using alglib::real_2d_array;

void report_errors(multilayerperceptron &network, const real_2d_array &samples, mlpreport &report)
{
    alglib::integer_1d_array indices;
    alglib::modelerrors metrics;
    alglib::mlpallerrorssubset(network, samples, samples.rows(), indices, -1, metrics);
    report.relclserror = metrics.relclserror;
    report.avgce = metrics.avgce;
    report.rmserror = metrics.rmserror;
    report.avgerror = metrics.avgerror;
    report.avgrelerror = metrics.avgrelerror;
}

void check_hessian_size(const multilayerperceptron &network)
{
    const auto weights = alglib::mlpgetweightscount(network);
    if (weights > element_limit / weights)
    {
        throw std::range_error("neural network training Hessian exceeds native storage");
    }
}

template <auto function, typename... Options>
Array train(multilayerperceptron &network, Array samples, double decay, ae_int_t restarts, Length count, Options... options)
{
    const auto n = count.value_or(samples.size());
    const auto shape = shape_of(network);
    auto report = training_report();
    ae_int_t status = -1;
    if (n > 0 && restarts > 0 && std::isfinite(decay) && (std::isfinite(options) && ...))
    {
        const auto data = read_samples(shape, samples, n);
        if (!has_valid_labels(shape, data))
        {
            status = -2;
        }
        else
        {
            if constexpr (std::is_same_v<decltype(function), decltype(&alglib::mlptrainlm)>)
            {
                check_hessian_size(network);
            }
            function(network, data, n, decay, restarts, options..., status, report, alglib::xdefault);
            if (status > 0)
            {
                report_errors(network, data, report);
            }
        }
    }
    Array result;
    result.push(status);
    result.push(std::move(report), true);
    return result;
}

Array early_stopping(multilayerperceptron &network, Array training, Array validation,
                     double decay, ae_int_t restarts, Length training_count, Length validation_count)
{
    const auto n = training_count.value_or(training.size());
    const auto m = validation_count.value_or(validation.size());
    const auto shape = shape_of(network);
    auto report = training_report();
    ae_int_t status = -1;
    if (n > 0 && m > 0 && (restarts > 0 || restarts == -1) && std::isfinite(decay))
    {
        const auto data = read_samples(shape, training, n);
        const auto held_out = read_samples(shape, validation, m);
        if (has_valid_labels(shape, data) && has_valid_labels(shape, held_out))
        {
            alglib::mlptraines(network, data, n, held_out, m, decay, restarts, status, report);
            if (status > 0)
            {
                report_errors(network, data, report);
            }
        }
        else
        {
            status = -2;
        }
    }
    Array result;
    result.push(status);
    result.push(std::move(report), true);
    return result;
}

template <auto function, typename... Options>
Array cross_validate(const multilayerperceptron &network, Array samples, ae_int_t folds, double decay,
                     ae_int_t restarts, Length count, Options... options)
{
    const auto n = count.value_or(samples.size());
    const auto shape = shape_of(network);
    auto report = training_report();
    auto cv = validation_report();
    ae_int_t status = -1;
    if (n > 0 && folds >= 2 && folds <= n && restarts > 0 && std::isfinite(decay) && (std::isfinite(options) && ...))
    {
        const auto data = read_samples(shape, samples, n);
        if (!has_valid_labels(shape, data))
        {
            status = -2;
        }
        else
        {
            if constexpr (std::is_same_v<decltype(function), decltype(&alglib::mlpkfoldcvlm)>)
            {
                check_hessian_size(network);
            }
            function(network, data, n, decay, restarts, options..., folds, status, report, cv, alglib::xdefault);
        }
    }
    Array result;
    result.push(status);
    result.push(std::move(report), true);
    result.push(std::move(cv), true);
    return result;
}
}

void bind_neural_network_training(Module raw)
{
    const Arg network("network"), samples("samples"), folds("folds");
    const auto decay = Arg("decay") = 0.001;
    const auto restarts = Arg("restarts") = ae_int_t{1};
    const auto step = Arg("weight_step") = 0.005;
    const auto iterations = Arg("max_iterations") = ae_int_t{0};
    const auto n = Arg("n") = Length{};
    raw.define_module_function("mlptrainlm", &train<alglib::mlptrainlm>, network, samples, decay, restarts, n)
       .define_module_function("mlptrainlbfgs",
          [](multilayerperceptron &model, Array rows, double d, ae_int_t r, double wstep, ae_int_t maxits, Length count) {
              return train<alglib::mlptrainlbfgs>(model, rows, d, r, count, wstep, maxits);
          }, network, samples, decay, restarts, step, iterations, n)
       .define_module_function("mlptraines", &early_stopping, network, Arg("training"), Arg("validation"), decay, restarts,
                               Arg("training_count") = Length{}, Arg("validation_count") = Length{})
       .define_module_function("mlpkfoldcvlm", &cross_validate<alglib::mlpkfoldcvlm>, network, samples, folds, decay, restarts, n)
       .define_module_function("mlpkfoldcvlbfgs",
          [](const multilayerperceptron &model, Array rows, ae_int_t k, double d, ae_int_t r,
             double wstep, ae_int_t maxits, Length count) {
              return cross_validate<alglib::mlpkfoldcvlbfgs>(model, rows, k, d, r, count, wstep, maxits);
          }, network, samples, folds, decay, restarts, step, iterations, n);
}
}
