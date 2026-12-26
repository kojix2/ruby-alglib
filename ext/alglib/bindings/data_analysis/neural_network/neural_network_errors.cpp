#include "bindings.hpp"
#include "data_analysis/neural_network/neural_network.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace neural_network;
using alglib::modelerrors;
using SparseSamples = const alglib::sparsematrix &;

template <typename Samples, auto measure>
auto error(multilayerperceptron &network, Samples samples, Length count)
{
    const auto [data, rows] = read_dataset(shape_of(network), samples, count);
    return measure(network, data, rows, alglib::xdefault);
}

template <typename Samples, auto measure>
double subset_error(multilayerperceptron &network, Samples samples, std::optional<Array> indices, Length count)
{
    const auto [data, rows] = read_dataset(shape_of(network), samples, count);
    const auto subset = read_subset(indices, rows);
    return measure(network, data, rows, subset.indices, subset.count, alglib::xdefault);
}

template <typename Samples, auto measure>
modelerrors all_errors(multilayerperceptron &network, Samples samples, std::optional<Array> indices, Length count)
{
    const auto [data, rows] = read_dataset(shape_of(network), samples, count);
    const auto subset = read_subset(indices, rows);
    modelerrors report;
    measure(network, data, rows, subset.indices, subset.count, report, alglib::xdefault);
    return report;
}
}

void bind_neural_network_errors(Module raw)
{
    define_class_under<modelerrors>(raw, "ModelErrors")
        .define_method("relclserror", [](const modelerrors &report) { return report.relclserror; })
        .define_method("avgce", [](const modelerrors &report) { return report.avgce; })
        .define_method("rmserror", [](const modelerrors &report) { return report.rmserror; })
        .define_method("avgerror", [](const modelerrors &report) { return report.avgerror; })
        .define_method("avgrelerror", [](const modelerrors &report) { return report.avgrelerror; });

    const Arg network("network"), samples("samples");
    const auto n = Arg("n") = Length{};
    const auto indices = Arg("indices") = std::optional<Array>{};
    raw.define_module_function("mlperror", &error<Array, alglib::mlperror>, network, samples, n)
       .define_module_function("mlperrorsparse", &error<SparseSamples, alglib::mlperrorsparse>, network, samples, n)
       .define_module_function("mlperrorn", &error<Array, alglib::mlperrorn>, network, samples, n)
       .define_module_function("mlpclserror", &error<Array, alglib::mlpclserror>, network, samples, n)
       .define_module_function("mlprelclserror", &error<Array, alglib::mlprelclserror>, network, samples, n)
       .define_module_function("mlprelclserrorsparse", &error<SparseSamples, alglib::mlprelclserrorsparse>, network, samples, n)
       .define_module_function("mlpavgce", &error<Array, alglib::mlpavgce>, network, samples, n)
       .define_module_function("mlpavgcesparse", &error<SparseSamples, alglib::mlpavgcesparse>, network, samples, n)
       .define_module_function("mlprmserror", &error<Array, alglib::mlprmserror>, network, samples, n)
       .define_module_function("mlprmserrorsparse", &error<SparseSamples, alglib::mlprmserrorsparse>, network, samples, n)
       .define_module_function("mlpavgerror", &error<Array, alglib::mlpavgerror>, network, samples, n)
       .define_module_function("mlpavgerrorsparse", &error<SparseSamples, alglib::mlpavgerrorsparse>, network, samples, n)
       .define_module_function("mlpavgrelerror", &error<Array, alglib::mlpavgrelerror>, network, samples, n)
       .define_module_function("mlpavgrelerrorsparse", &error<SparseSamples, alglib::mlpavgrelerrorsparse>, network, samples, n)
       .define_module_function("mlperrorsubset", &subset_error<Array, alglib::mlperrorsubset>, network, samples, indices, n)
       .define_module_function("mlperrorsparsesubset", &subset_error<SparseSamples, alglib::mlperrorsparsesubset>, network, samples, indices, n)
       .define_module_function("mlpallerrorssubset", &all_errors<Array, alglib::mlpallerrorssubset>, network, samples, indices, n)
       .define_module_function("mlpallerrorssparsesubset", &all_errors<SparseSamples, alglib::mlpallerrorssparsesubset>, network, samples, indices, n);
}
}
