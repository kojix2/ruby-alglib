#include "bindings.hpp"
#include "data_analysis/neural_network/neural_network.hpp"
#include "support/default_parameters.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace neural_network;
using alglib::real_1d_array;

template <auto function, typename... Dimensions>
multilayerperceptron create(Dimensions... dimensions)
{
    check_layers({dimensions...});
    multilayerperceptron network;
    function(dimensions..., network, alglib::xdefault);
    return network;
}

template <auto function, typename... Dimensions>
multilayerperceptron create_bounded(Dimensions... dimensions, double a, double b)
{
    check_layers({dimensions...});
    check_finite(a, b);
    multilayerperceptron network;
    function(dimensions..., a, b, network, alglib::xdefault);
    return network;
}

Array process(multilayerperceptron &network, Array inputs, Output output)
{
    real_1d_array results;
    alglib::mlpprocess(network, real_vector(inputs, alglib::mlpgetinputscount(network)), results);
    return output ? write_vector_buffer(*output, results) : to_ruby(results);
}

Array process_fresh(multilayerperceptron &network, Array inputs)
{
    real_1d_array results;
    alglib::mlpprocessi(network, real_vector(inputs, alglib::mlpgetinputscount(network)), results);
    return to_ruby(results);
}

multilayerperceptron copy(const multilayerperceptron &network)
{
    multilayerperceptron result;
    alglib::mlpcopy(network, result);
    return result;
}

Array properties(const multilayerperceptron &network)
{
    ae_int_t inputs, outputs, weights;
    alglib::mlpproperties(network, inputs, outputs, weights);
    ae_int_t dimensions[] = {inputs, outputs, weights};
    return Array(dimensions);
}

template <auto function>
Array scaling(const multilayerperceptron &network, ae_int_t i)
{
    double parameters[2];
    function(network, i, parameters[0], parameters[1], alglib::xdefault);
    return Array(parameters);
}

Array neuron_info(multilayerperceptron &network, ae_int_t layer, ae_int_t index)
{
    ae_int_t kind;
    double threshold;
    alglib::mlpgetneuroninfo(network, layer, index, kind, threshold);
    Array result;
    result.push(kind == -5 ? 0 : kind);
    result.push(threshold);
    return result;
}

Array activation(double value, ae_int_t kind)
{
    double results[3];
    alglib::mlpactivationfunction(value, kind, results[0], results[1], results[2]);
    return Array(results);
}

void initialize_preprocessor(multilayerperceptron &network, Array rows, Length n)
{
    const auto count = n.value_or(rows.size());
    if (count < 1)
    {
        throw std::invalid_argument("neural network preprocessing needs at least one row");
    }
    const auto shape = shape_of(network);
    const auto data = read_samples(shape, rows, count);
    alglib::mlpinitpreprocessor(network, data, count);
}

std::string serialize(const multilayerperceptron &network)
{
    std::string result;
    alglib::mlpserialize(network, result);
    return result;
}

multilayerperceptron unserialize(const std::string &text)
{
    multilayerperceptron result;
    alglib::mlpunserialize(text, result);
    return result;
}
}

void bind_neural_network(Module raw)
{
    define_class_under<multilayerperceptron>(raw, "MultilayerPerceptron")
        .define_method("call", &process_fresh, Arg("inputs"));

    const Arg inputs("inputs"), outputs("outputs"), hidden("hidden"), hidden1("hidden1"), hidden2("hidden2");
    const Arg bound("bound"), direction("direction"), a("a"), b("b");
    raw.define_module_function("mlpcreate0", &create<alglib::mlpcreate0, ae_int_t, ae_int_t>, inputs, outputs)
       .define_module_function("mlpcreate1", &create<alglib::mlpcreate1, ae_int_t, ae_int_t, ae_int_t>, inputs, hidden, outputs)
       .define_module_function("mlpcreate2", &create<alglib::mlpcreate2, ae_int_t, ae_int_t, ae_int_t, ae_int_t>,
                               inputs, hidden1, hidden2, outputs)
       .define_module_function("mlpcreateb0", &create_bounded<alglib::mlpcreateb0, ae_int_t, ae_int_t>,
                               inputs, outputs, bound, direction)
       .define_module_function("mlpcreateb1", &create_bounded<alglib::mlpcreateb1, ae_int_t, ae_int_t, ae_int_t>,
                               inputs, hidden, outputs, bound, direction)
       .define_module_function("mlpcreateb2", &create_bounded<alglib::mlpcreateb2, ae_int_t, ae_int_t, ae_int_t, ae_int_t>,
                               inputs, hidden1, hidden2, outputs, bound, direction)
       .define_module_function("mlpcreater0", &create_bounded<alglib::mlpcreater0, ae_int_t, ae_int_t>, inputs, outputs, a, b)
       .define_module_function("mlpcreater1", &create_bounded<alglib::mlpcreater1, ae_int_t, ae_int_t, ae_int_t>,
                               inputs, hidden, outputs, a, b)
       .define_module_function("mlpcreater2", &create_bounded<alglib::mlpcreater2, ae_int_t, ae_int_t, ae_int_t, ae_int_t>,
                               inputs, hidden1, hidden2, outputs, a, b)
       .define_module_function("mlpcreatec0", &create<alglib::mlpcreatec0, ae_int_t, ae_int_t>, inputs, outputs)
       .define_module_function("mlpcreatec1", &create<alglib::mlpcreatec1, ae_int_t, ae_int_t, ae_int_t>, inputs, hidden, outputs)
       .define_module_function("mlpcreatec2", &create<alglib::mlpcreatec2, ae_int_t, ae_int_t, ae_int_t, ae_int_t>,
                               inputs, hidden1, hidden2, outputs);

    const Arg network("network"), index("index"), layer("layer"), kind("kind"), mean("mean"), sigma("sigma");
    raw.define_module_function("mlpproperties", &properties, network)
       .define_module_function("mlpgetinputscount", with_default_parameters<alglib::mlpgetinputscount>(), network)
       .define_module_function("mlpgetoutputscount", with_default_parameters<alglib::mlpgetoutputscount>(), network)
       .define_module_function("mlpgetweightscount", with_default_parameters<alglib::mlpgetweightscount>(), network)
       .define_module_function("mlpgetlayerscount", with_default_parameters<alglib::mlpgetlayerscount>(), network)
       .define_module_function("mlpgetlayersize", with_default_parameters<alglib::mlpgetlayersize>(), network, layer)
       .define_module_function("mlpissoftmax", with_default_parameters<alglib::mlpissoftmax>(), network)
       .define_module_function("mlpcopy", &copy, network)
       .define_module_function("mlpcopytunableparameters", with_default_parameters<alglib::mlpcopytunableparameters>(),
                               Arg("source"), Arg("destination"))
       .define_module_function("mlprandomize", with_default_parameters<alglib::mlprandomize>(), network)
       .define_module_function("mlprandomizefull", with_default_parameters<alglib::mlprandomizefull>(), network)
       .define_module_function("mlpinitpreprocessor", &initialize_preprocessor, network, Arg("samples"), Arg("n") = Length{})
       .define_module_function("mlpgetinputscaling", &scaling<alglib::mlpgetinputscaling>, network, index)
       .define_module_function("mlpgetoutputscaling", &scaling<alglib::mlpgetoutputscaling>, network, index)
       .define_module_function("mlpsetinputscaling", with_default_parameters<alglib::mlpsetinputscaling>(), network, index, mean, sigma)
       .define_module_function("mlpsetoutputscaling", with_default_parameters<alglib::mlpsetoutputscaling>(), network, index, mean, sigma)
       .define_module_function("mlpgetneuroninfo", &neuron_info, network, layer, index)
       .define_module_function("mlpsetneuroninfo", with_default_parameters<alglib::mlpsetneuroninfo>(),
                               network, layer, index, kind, Arg("threshold"))
       .define_module_function("mlpgetweight", with_default_parameters<alglib::mlpgetweight>(),
                               network, Arg("from_layer"), Arg("from_index"), Arg("to_layer"), Arg("to_index"))
       .define_module_function("mlpsetweight", with_default_parameters<alglib::mlpsetweight>(),
                               network, Arg("from_layer"), Arg("from_index"), Arg("to_layer"), Arg("to_index"), Arg("weight"))
       .define_module_function("mlpactivationfunction", &activation, Arg("value"), kind)
       .define_module_function("mlpprocess", &process, network, inputs, Arg("output") = Output{})
       .define_module_function("mlpprocessi", &process_fresh, network, inputs)
       .define_module_function("mlpserialize", &serialize, network)
       .define_module_function("mlpunserialize", &unserialize, Arg("text"));
}
}
