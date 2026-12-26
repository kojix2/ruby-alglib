#include "bindings.hpp"
#include "data_analysis/neural_network/neural_network_ensemble.hpp"
#include "support/default_parameters.hpp"
#include <algorithm>
#include <cmath>

namespace ruby_alglib::neural_network
{
Shape shape_of(const alglib::mlpensemble &ensemble)
{
    ae_int_t inputs, outputs;
    alglib::mlpeproperties(ensemble, inputs, outputs);
    return {inputs, outputs, alglib::mlpeissoftmax(ensemble)};
}
}

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace neural_network;
using alglib::mlpensemble;
using alglib::real_1d_array;

void check_ensemble_size(ae_int_t size, ae_int_t parameters)
{
    if (size < 1)
    {
        throw std::invalid_argument("neural network ensemble must contain at least one model");
    }
    if (size > element_limit / parameters)
    {
        throw std::range_error("neural network ensemble exceeds native storage");
    }
}

template <auto function, typename... Dimensions>
mlpensemble create(Dimensions... dimensions, ae_int_t size)
{
    const auto capacity = check_layers({dimensions...});
    check_ensemble_size(size, capacity);
    mlpensemble ensemble;
    function(dimensions..., size, ensemble, alglib::xdefault);
    return ensemble;
}

template <auto function, typename... Dimensions>
mlpensemble create_bounded(Dimensions... dimensions, double a, double b, ae_int_t size)
{
    const auto capacity = check_layers({dimensions...});
    check_ensemble_size(size, capacity);
    check_finite(a, b);
    mlpensemble ensemble;
    function(dimensions..., a, b, size, ensemble, alglib::xdefault);
    return ensemble;
}

mlpensemble create_from_network(const multilayerperceptron &network, ae_int_t size)
{
    const auto shape = shape_of(network);
    const auto parameters = std::max(alglib::mlpgetweightscount(network), shape.classification ? shape.inputs : shape.columns());
    check_ensemble_size(size, parameters);
    mlpensemble ensemble;
    alglib::mlpecreatefromnetwork(network, size, ensemble);
    return ensemble;
}

Array properties(const mlpensemble &ensemble)
{
    ae_int_t dims[2];
    alglib::mlpeproperties(ensemble, dims[0], dims[1]);
    return Array(dims);
}

Array process(mlpensemble &ensemble, Array features, Output output)
{
    real_1d_array results;
    alglib::mlpeprocess(ensemble, real_vector(features, shape_of(ensemble).inputs), results);
    return output ? write_vector_buffer(*output, results) : to_ruby(results);
}

Array process_fresh(mlpensemble &ensemble, Array features)
{
    real_1d_array results;
    alglib::mlpeprocessi(ensemble, real_vector(features, shape_of(ensemble).inputs), results);
    return to_ruby(results);
}

template <auto measure>
double error(mlpensemble &ensemble, Array samples, Length count)
{
    const auto n = count.value_or(samples.size());
    if (n == 0)
    {
        return 0.0;
    }
    const auto data = checked_samples(shape_of(ensemble), samples, n);
    return measure(ensemble, data, n, alglib::xdefault);
}

std::string serialize(const mlpensemble &ensemble)
{
    std::string result;
    alglib::mlpeserialize(ensemble, result);
    return result;
}

mlpensemble unserialize(const std::string &text)
{
    mlpensemble ensemble;
    alglib::mlpeunserialize(text, ensemble);
    const auto shape = shape_of(ensemble);
    const auto &state = *ensemble.c_ptr();
    const auto size = state.ensemblesize;
    const auto weights = state.network.weights.cnt;
    const auto scalings = shape.classification ? shape.inputs : shape.columns();
    if (size < 1 || weights < 1 || scalings < 1 || size > element_limit / std::max(weights, scalings) ||
        state.weights.cnt != size * weights || state.columnmeans.cnt != size * scalings ||
        state.columnsigmas.cnt != size * scalings)
    {
        throw std::invalid_argument("invalid serialized neural network ensemble");
    }
    return ensemble;
}
}

void bind_neural_network_ensemble(Module raw)
{
    define_class_under<mlpensemble>(raw, "MLPEnsemble").define_method("call", &process_fresh, Arg("inputs"));
    const Arg inputs("inputs"), outputs("outputs"), hidden("hidden"), first("hidden1"), second("hidden2"), size("size");
    const Arg a("a"), b("b"), bound("bound"), direction("direction"), ensemble("ensemble"), samples("samples");
    const auto n = Arg("n") = Length{};
    raw.define_module_function("mlpecreate0", &create<alglib::mlpecreate0, ae_int_t, ae_int_t>, inputs, outputs, size)
       .define_module_function("mlpecreate1", &create<alglib::mlpecreate1, ae_int_t, ae_int_t, ae_int_t>, inputs, hidden, outputs, size)
       .define_module_function("mlpecreate2", &create<alglib::mlpecreate2, ae_int_t, ae_int_t, ae_int_t, ae_int_t>,
                               inputs, first, second, outputs, size)
       .define_module_function("mlpecreateb0", &create_bounded<alglib::mlpecreateb0, ae_int_t, ae_int_t>,
                               inputs, outputs, bound, direction, size)
       .define_module_function("mlpecreateb1", &create_bounded<alglib::mlpecreateb1, ae_int_t, ae_int_t, ae_int_t>,
                               inputs, hidden, outputs, bound, direction, size)
       .define_module_function("mlpecreateb2", &create_bounded<alglib::mlpecreateb2, ae_int_t, ae_int_t, ae_int_t, ae_int_t>,
                               inputs, first, second, outputs, bound, direction, size)
       .define_module_function("mlpecreater0", &create_bounded<alglib::mlpecreater0, ae_int_t, ae_int_t>, inputs, outputs, a, b, size)
       .define_module_function("mlpecreater1", &create_bounded<alglib::mlpecreater1, ae_int_t, ae_int_t, ae_int_t>,
                               inputs, hidden, outputs, a, b, size)
       .define_module_function("mlpecreater2", &create_bounded<alglib::mlpecreater2, ae_int_t, ae_int_t, ae_int_t, ae_int_t>,
                               inputs, first, second, outputs, a, b, size)
       .define_module_function("mlpecreatec0", &create<alglib::mlpecreatec0, ae_int_t, ae_int_t>, inputs, outputs, size)
       .define_module_function("mlpecreatec1", &create<alglib::mlpecreatec1, ae_int_t, ae_int_t, ae_int_t>, inputs, hidden, outputs, size)
       .define_module_function("mlpecreatec2", &create<alglib::mlpecreatec2, ae_int_t, ae_int_t, ae_int_t, ae_int_t>,
                               inputs, first, second, outputs, size)
       .define_module_function("mlpecreatefromnetwork", &create_from_network, Arg("network"), size)
       .define_module_function("mlperandomize", with_default_parameters<alglib::mlperandomize>(), ensemble)
       .define_module_function("mlpeproperties", &properties, ensemble)
       .define_module_function("mlpeissoftmax", with_default_parameters<alglib::mlpeissoftmax>(), ensemble)
       .define_module_function("mlpeprocess", &process, ensemble, inputs, Arg("output") = Output{})
       .define_module_function("mlpeprocessi", &process_fresh, ensemble, inputs)
       .define_module_function("mlperelclserror", &error<alglib::mlperelclserror>, ensemble, samples, n)
       .define_module_function("mlpeavgce", &error<alglib::mlpeavgce>, ensemble, samples, n)
       .define_module_function("mlpermserror", &error<alglib::mlpermserror>, ensemble, samples, n)
       .define_module_function("mlpeavgerror", &error<alglib::mlpeavgerror>, ensemble, samples, n)
       .define_module_function("mlpeavgrelerror", &error<alglib::mlpeavgrelerror>, ensemble, samples, n)
       .define_module_function("mlpeserialize", &serialize, ensemble)
       .define_module_function("mlpeunserialize", &unserialize, Arg("text"));
}
}
