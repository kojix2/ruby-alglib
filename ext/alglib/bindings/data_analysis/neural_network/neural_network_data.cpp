#include "data_analysis/neural_network/neural_network.hpp"
#include "linear_algebra/sparse/sparse_inputs.hpp"
#include <cmath>

namespace ruby_alglib::neural_network
{
namespace
{
bool valid_label(double target, ae_int_t outputs)
{
    const auto label = std::floor(target + 0.5);
    return label >= 0 && static_cast<long double>(label) < static_cast<long double>(outputs);
}
}

Shape shape_of(const multilayerperceptron &network)
{
    return {alglib::mlpgetinputscount(network), alglib::mlpgetoutputscount(network), alglib::mlpissoftmax(network)};
}

ae_int_t check_layers(std::initializer_list<ae_int_t> layers)
{
    // ALGLIB stores five index fields for each high-level connection.
    constexpr auto limit = element_limit / 8;
    ae_int_t previous = 0;
    ae_int_t weights = 0;
    for (const auto width : layers)
    {
        if (width < 1)
        {
            throw std::invalid_argument("neural network layers must have positive sizes");
        }
        if (width > (limit - weights) / (previous + 1))
        {
            throw std::range_error("neural network dimensions exceed native storage");
        }
        weights += (previous + 1) * width;
        previous = width;
    }
    return weights;
}

void check_finite(double a, double b)
{
    if (!std::isfinite(a) || !std::isfinite(b))
    {
        throw std::invalid_argument("neural network parameters must be finite");
    }
}

alglib::real_2d_array read_samples(const Shape &shape, Rice::Array samples, ae_int_t rows)
{
    if (rows > element_limit / shape.columns())
    {
        throw std::range_error("neural network data exceeds native storage");
    }

    auto data = real_matrix(samples, rows, shape.columns());
    for (ae_int_t row = 0; row < data.rows(); ++row)
    {
        for (ae_int_t col = 0; col < data.cols(); ++col)
        {
            if (!std::isfinite(data[row][col]))
            {
                throw std::invalid_argument("neural network data must be finite");
            }
        }
    }
    return data;
}

bool has_valid_labels(const Shape &shape, const alglib::real_2d_array &samples)
{
    if (shape.classification)
    {
        for (ae_int_t row = 0; row < samples.rows(); ++row)
        {
            if (!valid_label(samples[row][shape.inputs], shape.outputs))
            {
                return false;
            }
        }
    }
    return true;
}

void check_labels(const Shape &shape, const alglib::real_2d_array &samples)
{
    if (!has_valid_labels(shape, samples))
    {
        throw std::invalid_argument("class label is outside the neural network output range");
    }
}

alglib::real_2d_array checked_samples(const Shape &shape, Rice::Array samples, ae_int_t rows)
{
    auto data = read_samples(shape, samples, rows);
    check_labels(shape, data);
    return data;
}

Dataset<alglib::real_2d_array> read_dataset(const Shape &shape, Rice::Array samples, Length count)
{
    const auto rows = count.value_or(samples.size());
    return {checked_samples(shape, samples, rows), rows};
}

Dataset<const alglib::sparsematrix &> read_dataset(const Shape &shape, const alglib::sparsematrix &samples, Length count)
{
    const auto available = alglib::sparsegetnrows(samples);
    const auto rows = count.value_or(available);
    if (!alglib::sparseiscrs(samples) || rows < 0 || rows > available ||
        alglib::sparsegetncols(samples) < shape.columns())
    {
        throw std::invalid_argument("neural network data must be an initialized CRS matrix of the requested size");
    }
    require_initialized_crs(samples);
    const auto &matrix = *samples.c_ptr();
    for (ae_int_t row = 0; row < rows; ++row)
    {
        for (auto index = matrix.ridx.ptr.p_int[row]; index < matrix.ridx.ptr.p_int[row + 1]; ++index)
        {
            const auto col = matrix.idx.ptr.p_int[index];
            const auto value = matrix.vals.ptr.p_double[index];
            if (col < shape.columns() && !std::isfinite(value))
            {
                throw std::invalid_argument("neural network data must be finite");
            }
            if (shape.classification && col == shape.inputs && !valid_label(value, shape.outputs))
            {
                throw std::invalid_argument("class label is outside the neural network output range");
            }
        }
    }
    return {samples, rows};
}

SampleSubset read_subset(std::optional<Rice::Array> indices, ae_int_t rows)
{
    if (!indices)
    {
        return {};
    }
    const auto count = indices->size();
    auto values = integer_vector(*indices, count);
    for (ae_int_t index = 0; index < count; ++index)
    {
        if (values[index] < 0 || values[index] >= rows)
        {
            throw std::invalid_argument("neural network sample index is out of range");
        }
    }
    return {values, count};
}
}
