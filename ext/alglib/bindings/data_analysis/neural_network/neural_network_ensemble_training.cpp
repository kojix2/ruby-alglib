#include "bindings.hpp"
#include "data_analysis/neural_network/neural_network_ensemble.hpp"
#include "data_analysis/neural_network/neural_network_trainer.hpp"
#include <cmath>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace neural_network;
using alglib::mlpensemble;
using alglib::mlpreport;

template <auto function, typename... Options>
Array bagging(mlpensemble &ensemble, Array samples, double decay, ae_int_t restarts, Length count, Options... options)
{
    const auto n = count.value_or(samples.size());
    const auto shape = shape_of(ensemble);
    auto report = training_report();
    auto oob = validation_report();
    ae_int_t status = -1;
    if (n > 0 && restarts > 0 && std::isfinite(decay) && (std::isfinite(options) && ...))
    {
        const auto data = read_samples(shape, samples, n);
        if (has_valid_labels(shape, data))
        {
            if constexpr (std::is_same_v<decltype(function), decltype(&alglib::mlpebagginglm)>)
            {
                const auto weights = ensemble.c_ptr()->network.weights.cnt;
                if (weights > element_limit / weights)
                {
                    throw std::range_error("neural network training Hessian exceeds native storage");
                }
            }
            function(ensemble, data, n, decay, restarts, options..., status, report, oob, alglib::xdefault);
        }
        else
        {
            status = -2;
        }
    }
    Array result;
    result.push(status);
    result.push(std::move(report), true);
    result.push(std::move(oob), true);
    return result;
}

Array early_stopping(mlpensemble &ensemble, Array samples, double decay, ae_int_t restarts, Length count)
{
    const auto n = count.value_or(samples.size());
    const auto shape = shape_of(ensemble);
    auto report = training_report();
    ae_int_t status = -1;
    if (n > 1 && restarts > 0 && std::isfinite(decay))
    {
        const auto data = read_samples(shape, samples, n);
        if (has_valid_labels(shape, data))
        {
            alglib::mlpetraines(ensemble, data, n, decay, restarts, status, report);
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

mlpreport train_ensemble(Trainer &trainer, mlpensemble &ensemble, ae_int_t restarts)
{
    auto report = training_report();
    trainer.step = Trainer::Step::idle;
    alglib::mlptrainensemblees(trainer.native, ensemble, restarts, report);
    return report;
}
}

void bind_neural_network_ensemble_training(Module raw)
{
    const Arg trainer("trainer"), ensemble("ensemble"), samples("samples");
    const auto decay = Arg("decay") = 0.001;
    const auto restarts = Arg("restarts") = ae_int_t{1};
    const auto n = Arg("n") = Length{};
    raw.define_module_function("mlpebagginglm", &bagging<alglib::mlpebagginglm>, ensemble, samples, decay, restarts, n)
       .define_module_function("mlpebagginglbfgs",
          [](mlpensemble &model, Array data, double d, ae_int_t r, double step, ae_int_t iterations, Length count) {
              return bagging<alglib::mlpebagginglbfgs>(model, data, d, r, count, step, iterations);
          }, ensemble, samples, decay, restarts, Arg("weight_step") = 0.005, Arg("max_iterations") = ae_int_t{0}, n)
       .define_module_function("mlpetraines", &early_stopping, ensemble, samples, decay, restarts, n)
       .define_module_function("mlptrainensemblees", &train_ensemble, trainer, ensemble, Arg("restarts") = ae_int_t{1});
}
}
