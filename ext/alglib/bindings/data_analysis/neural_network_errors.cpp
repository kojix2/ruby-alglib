#include "bindings.hpp"
#include "data_analysis/neural_network.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace neural_network;
using alglib::modelerrors;
using alglib::sparsematrix;

template <auto measure>
auto dense_error(multilayerperceptron &network, Array samples, Length count)
{
    const auto n = count.value_or(samples.size());
    const auto data = checked_samples(shape_of(network), samples, n);
    return measure(network, data, n, alglib::xdefault);
}

template <auto measure>
double sparse_error(multilayerperceptron &network, const sparsematrix &samples, Length count)
{
    const auto n = count.value_or(alglib::sparsegetnrows(samples));
    check_sparse(shape_of(network), samples, n);
    return measure(network, samples, n, alglib::xdefault);
}

template <auto measure>
double dense_subset_error(multilayerperceptron &network, Array samples, std::optional<Array> indices, Length count)
{
    const auto n = count.value_or(samples.size());
    const auto data = checked_samples(shape_of(network), samples, n);
    const auto subset = read_subset(indices, n);
    return measure(network, data, n, subset.indices, subset.count, alglib::xdefault);
}

template <auto measure>
double sparse_subset_error(multilayerperceptron &network, const sparsematrix &samples, std::optional<Array> indices, Length count)
{
    const auto n = count.value_or(alglib::sparsegetnrows(samples));
    check_sparse(shape_of(network), samples, n);
    const auto subset = read_subset(indices, n);
    return measure(network, samples, n, subset.indices, subset.count, alglib::xdefault);
}

modelerrors all_errors(multilayerperceptron &network, Array samples, std::optional<Array> indices, Length count)
{
    const auto n = count.value_or(samples.size());
    const auto data = checked_samples(shape_of(network), samples, n);
    const auto subset = read_subset(indices, n);
    modelerrors report;
    alglib::mlpallerrorssubset(network, data, n, subset.indices, subset.count, report);
    return report;
}

modelerrors all_sparse_errors(multilayerperceptron &network, const sparsematrix &samples, std::optional<Array> indices, Length count)
{
    const auto n = count.value_or(alglib::sparsegetnrows(samples));
    check_sparse(shape_of(network), samples, n);
    const auto subset = read_subset(indices, n);
    modelerrors report;
    alglib::mlpallerrorssparsesubset(network, samples, n, subset.indices, subset.count, report);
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
    raw.define_module_function("mlperror", &dense_error<alglib::mlperror>, network, samples, n)
       .define_module_function("mlperrorsparse", &sparse_error<alglib::mlperrorsparse>, network, samples, n)
       .define_module_function("mlperrorn", &dense_error<alglib::mlperrorn>, network, samples, n)
       .define_module_function("mlpclserror", &dense_error<alglib::mlpclserror>, network, samples, n)
       .define_module_function("mlprelclserror", &dense_error<alglib::mlprelclserror>, network, samples, n)
       .define_module_function("mlprelclserrorsparse", &sparse_error<alglib::mlprelclserrorsparse>, network, samples, n)
       .define_module_function("mlpavgce", &dense_error<alglib::mlpavgce>, network, samples, n)
       .define_module_function("mlpavgcesparse", &sparse_error<alglib::mlpavgcesparse>, network, samples, n)
       .define_module_function("mlprmserror", &dense_error<alglib::mlprmserror>, network, samples, n)
       .define_module_function("mlprmserrorsparse", &sparse_error<alglib::mlprmserrorsparse>, network, samples, n)
       .define_module_function("mlpavgerror", &dense_error<alglib::mlpavgerror>, network, samples, n)
       .define_module_function("mlpavgerrorsparse", &sparse_error<alglib::mlpavgerrorsparse>, network, samples, n)
       .define_module_function("mlpavgrelerror", &dense_error<alglib::mlpavgrelerror>, network, samples, n)
       .define_module_function("mlpavgrelerrorsparse", &sparse_error<alglib::mlpavgrelerrorsparse>, network, samples, n)
       .define_module_function("mlperrorsubset", &dense_subset_error<alglib::mlperrorsubset>, network, samples, indices, n)
       .define_module_function("mlperrorsparsesubset", &sparse_subset_error<alglib::mlperrorsparsesubset>, network, samples, indices, n)
       .define_module_function("mlpallerrorssubset", &all_errors, network, samples, indices, n)
       .define_module_function("mlpallerrorssparsesubset", &all_sparse_errors, network, samples, indices, n);
}
}
