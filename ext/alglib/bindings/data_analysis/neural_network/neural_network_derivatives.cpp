#include "bindings.hpp"
#include "data_analysis/neural_network/neural_network.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace neural_network;
using alglib::real_1d_array;
using alglib::real_2d_array;
using SparseSamples = const alglib::sparsematrix &;

Array gradient_result(double loss, const real_1d_array &values)
{
    Array result;
    result.push(loss);
    result.push(to_ruby(values));
    return result;
}

template <auto differentiate>
Array sample_gradient(multilayerperceptron &network, Array features, Array targets)
{
    const auto shape = shape_of(network);
    const auto x = real_vector(features, shape.inputs);
    const auto target = real_vector(targets, shape.outputs);
    double loss;
    real_1d_array gradient;
    differentiate(network, x, target, loss, gradient, alglib::xdefault);
    return gradient_result(loss, gradient);
}

template <typename Samples, auto differentiate>
Array batch_gradient(multilayerperceptron &network, Samples samples, Length count)
{
    const auto [data, rows] = read_dataset(shape_of(network), samples, count);
    double loss;
    real_1d_array gradient;
    differentiate(network, data, rows, loss, gradient, alglib::xdefault);
    return gradient_result(loss, gradient);
}

template <typename Samples, auto differentiate>
Array subset_gradient(multilayerperceptron &network, Samples samples, std::optional<Array> indices, Length count)
{
    const auto [data, rows] = read_dataset(shape_of(network), samples, count);
    const auto subset = read_subset(indices, rows);
    double loss;
    real_1d_array gradient;
    differentiate(network, data, rows, subset.indices, subset.count, loss, gradient, alglib::xdefault);
    return gradient_result(loss, gradient);
}

template <auto differentiate>
Array hessian(multilayerperceptron &network, Array samples, Length count)
{
    const auto weights = alglib::mlpgetweightscount(network);
    if (weights > element_limit / weights)
    {
        throw std::range_error("neural network Hessian exceeds native storage");
    }
    const auto [data, rows] = read_dataset(shape_of(network), samples, count);
    double loss;
    real_1d_array gradient;
    real_2d_array hessian;
    gradient.setlength(weights);
    hessian.setlength(weights, weights);
    differentiate(network, data, rows, loss, gradient, hessian, alglib::xdefault);
    auto result = gradient_result(loss, gradient);
    result.push(to_ruby(hessian));
    return result;
}
}

void bind_neural_network_derivatives(Module raw)
{
    const Arg network("network"), samples("samples"), features("features"), targets("targets");
    const auto n = Arg("n") = Length{};
    const auto indices = Arg("indices") = std::optional<Array>{};
    raw.define_module_function("mlpgrad", &sample_gradient<alglib::mlpgrad>, network, features, targets)
       .define_module_function("mlpgradn", &sample_gradient<alglib::mlpgradn>, network, features, targets)
       .define_module_function("mlpgradbatch", &batch_gradient<Array, alglib::mlpgradbatch>, network, samples, n)
       .define_module_function("mlpgradnbatch", &batch_gradient<Array, alglib::mlpgradnbatch>, network, samples, n)
       .define_module_function("mlpgradbatchsparse", &batch_gradient<SparseSamples, alglib::mlpgradbatchsparse>, network, samples, n)
       .define_module_function("mlpgradbatchsubset", &subset_gradient<Array, alglib::mlpgradbatchsubset>, network, samples, indices, n)
       .define_module_function("mlpgradbatchsparsesubset", &subset_gradient<SparseSamples, alglib::mlpgradbatchsparsesubset>, network, samples, indices, n)
       .define_module_function("mlphessianbatch", &hessian<alglib::mlphessianbatch>, network, samples, n)
       .define_module_function("mlphessiannbatch", &hessian<alglib::mlphessiannbatch>, network, samples, n);
}
}
