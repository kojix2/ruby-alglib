#include "bindings.hpp"
#include "support/arrays.hpp"
#include "statistics.h"
#include <algorithm>
#include <optional>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::real_2d_array;
using Length = std::optional<ae_int_t>;

ae_int_t length(const Array &input, Length n)
{
    return n.value_or(input.size());
}

using SampleScalar = double (*)(const real_1d_array &, ae_int_t, alglib::xparams);
using SampleOutput = void (*)(const real_1d_array &, ae_int_t, double &, alglib::xparams);
using PairScalar = double (*)(const real_1d_array &, const real_1d_array &, ae_int_t, alglib::xparams);

template <SampleScalar function>
double sample_scalar(Array values, Length n)
{
    const ae_int_t size = length(values, n);
    const auto input = real_vector(values, size);
    return function(input, size, alglib::xdefault);
}

template <SampleOutput function>
double sample_output(Array values, Length n)
{
    const ae_int_t size = length(values, n);
    const auto input = real_vector(values, size);
    double result = 0;
    function(input, size, result, alglib::xdefault);
    return result;
}

template <PairScalar function>
double paired_statistic(Array x, Array y, Length n)
{
    if (!n && x.size() != y.size())
    {
        throw std::invalid_argument("x and y must be the same size when n is omitted");
    }
    const ae_int_t size = length(x, n);
    const auto a = real_vector(x, size);
    const auto b = real_vector(y, size);
    return function(a, b, size, alglib::xdefault);
}

Hash moments(Array values, Length n)
{
    const ae_int_t size = length(values, n);
    const auto input = real_vector(values, size);
    double mean, variance, skewness, kurtosis;
    alglib::samplemoments(input, size, mean, variance, skewness, kurtosis, alglib::xdefault);
    Hash result;
    result["mean"] = mean;
    result["variance"] = variance;
    result["skewness"] = skewness;
    result["kurtosis"] = kurtosis;
    return result;
}

double percentile(Array values, double p, Length n)
{
    const ae_int_t size = length(values, n);
    const auto input = real_vector(values, size);
    double result = 0;
    alglib::samplepercentile(input, size, p, result);
    return result;
}

using MatrixStat = void (*)(const real_2d_array &, ae_int_t, ae_int_t, real_2d_array &, alglib::xparams);
using CrossStat = void (*)(const real_2d_array &, const real_2d_array &, ae_int_t,
                           ae_int_t, ae_int_t, real_2d_array &, alglib::xparams);
using Rank = void (*)(real_2d_array &, ae_int_t, ae_int_t, alglib::xparams);

ae_int_t dimension(Length size, ae_int_t full)
{
    const ae_int_t count = size.value_or(full);
    if (count < 0 || count > full)
    {
        throw std::invalid_argument("requested matrix dimensions exceed the input size");
    }
    return count;
}

template <MatrixStat function>
Array matrix_statistic(Array values, Length n, Length m)
{
    const auto matrix = real_matrix(values);
    real_2d_array result;
    function(matrix, dimension(n, matrix.rows()), dimension(m, matrix.cols()), result, alglib::xdefault);
    return to_ruby(result);
}

template <CrossStat function>
Array cross_statistic(Array x, Array y, Length n, Length m1, Length m2)
{
    const auto a = real_matrix(x);
    const auto b = real_matrix(y);
    if (!n && a.rows() != b.rows())
    {
        throw std::invalid_argument("x and y must have the same number of rows when n is omitted");
    }
    const ae_int_t rows = dimension(n, std::min(a.rows(), b.rows()));
    real_2d_array result;
    function(a, b, rows, dimension(m1, a.cols()), dimension(m2, b.cols()), result, alglib::xdefault);
    return to_ruby(result);
}

template <Rank rank>
Array rank_rows(Array values, Length n, Length m)
{
    Rice::detail::protect(rb_check_frozen, values.value());
    auto matrix = real_matrix(values);
    const ae_int_t rows = dimension(n, matrix.rows());
    const ae_int_t columns = dimension(m, matrix.cols());
    rank(matrix, rows, columns, alglib::xdefault);
    Array output(Rice::detail::protect(rb_ary_dup, values.value()));
    for (ae_int_t i = 0; i < rows; ++i)
    {
        Array row(Rice::detail::protect(rb_ary_dup, values[i].value()));
        for (ae_int_t j = 0; j < columns; ++j)
        {
            row[j] = matrix[i][j];
        }
        output[i] = row;
    }
    Rice::detail::protect(rb_ary_replace, values.value(), output.value());
    return values;
}

}

void bind_descriptive_statistics(Module raw)
{
    const auto n = Arg("n") = Length{};
    const auto m = Arg("m") = Length{};
    const auto m1 = Arg("m1") = Length{};
    const auto m2 = Arg("m2") = Length{};
    raw.define_module_function("samplemoments", &moments, Arg("values"), n)
       .define_module_function("samplemean", &sample_scalar<alglib::samplemean>, Arg("values"), n)
       .define_module_function("samplevariance", &sample_scalar<alglib::samplevariance>, Arg("values"), n)
       .define_module_function("sampleskewness", &sample_scalar<alglib::sampleskewness>, Arg("values"), n)
       .define_module_function("samplekurtosis", &sample_scalar<alglib::samplekurtosis>, Arg("values"), n)
       .define_module_function("sampleadev", &sample_output<alglib::sampleadev>, Arg("values"), n)
       .define_module_function("samplemedian", &sample_output<alglib::samplemedian>, Arg("values"), n)
       .define_module_function("samplepercentile", &percentile, Arg("values"), Arg("p"), n)
       .define_module_function("cov2", &paired_statistic<alglib::cov2>, Arg("x"), Arg("y"), n)
       .define_module_function("pearsoncorr2", &paired_statistic<alglib::pearsoncorr2>, Arg("x"), Arg("y"), n)
       .define_module_function("spearmancorr2", &paired_statistic<alglib::spearmancorr2>, Arg("x"), Arg("y"), n)
       .define_module_function("pearsoncorrelation", &paired_statistic<alglib::pearsoncorrelation>, Arg("x"), Arg("y"), n)
       .define_module_function("spearmanrankcorrelation", &paired_statistic<alglib::spearmanrankcorrelation>,
                               Arg("x"), Arg("y"), n)
       .define_module_function("covm", &matrix_statistic<alglib::covm>, Arg("values"), n, m)
       .define_module_function("pearsoncorrm", &matrix_statistic<alglib::pearsoncorrm>, Arg("values"), n, m)
       .define_module_function("spearmancorrm", &matrix_statistic<alglib::spearmancorrm>, Arg("values"), n, m)
       .define_module_function("covm2", &cross_statistic<alglib::covm2>, Arg("x"), Arg("y"), n, m1, m2)
       .define_module_function("pearsoncorrm2", &cross_statistic<alglib::pearsoncorrm2>, Arg("x"), Arg("y"), n, m1, m2)
       .define_module_function("spearmancorrm2", &cross_statistic<alglib::spearmancorrm2>, Arg("x"), Arg("y"), n, m1, m2)
       .define_module_function("rankdata", &rank_rows<alglib::rankdata>, Arg("values"), n, m)
       .define_module_function("rankdatacentered", &rank_rows<alglib::rankdatacentered>, Arg("values"), n, m);
}
}
