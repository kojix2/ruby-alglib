#pragma once

#include "dataanalysis.h"
#include "support/arrays.hpp"
#include <initializer_list>
#include <limits>

namespace ruby_alglib::neural_network
{
using alglib::ae_int_t;
using alglib::multilayerperceptron;
using Length = std::optional<ae_int_t>;
using Output = std::optional<Rice::Array>;
constexpr auto element_limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));

struct Shape
{
    ae_int_t inputs;
    ae_int_t outputs;
    bool classification;

    ae_int_t columns() const { return inputs + (classification ? 1 : outputs); }
};

Shape shape_of(const multilayerperceptron &network);
ae_int_t check_layers(std::initializer_list<ae_int_t> layers);
void check_finite(double a, double b);
alglib::real_2d_array read_samples(const Shape &shape, Rice::Array samples, ae_int_t rows);
bool has_valid_labels(const Shape &shape, const alglib::real_2d_array &samples);
void check_labels(const Shape &shape, const alglib::real_2d_array &samples);
alglib::real_2d_array checked_samples(const Shape &shape, Rice::Array samples, ae_int_t rows);

template <typename Matrix>
struct Dataset
{
    Matrix values;
    ae_int_t rows;
};

Dataset<alglib::real_2d_array> read_dataset(const Shape &shape, Rice::Array samples, Length count);
Dataset<const alglib::sparsematrix &> read_dataset(const Shape &shape, const alglib::sparsematrix &samples, Length count);

struct SampleSubset
{
    alglib::integer_1d_array indices;
    ae_int_t count = -1;
};

SampleSubset read_subset(std::optional<Rice::Array> indices, ae_int_t rows);
}
