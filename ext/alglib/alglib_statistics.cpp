#include "alglib_statistics.h"
#include <algorithm>
#include <optional>

// 1D array statistical functions
Hash rb_samplemoments(Array x)
{
    Hash result;
    auto a = ruby_array_to_real_1d_array(x);
    double mean, variance, skewness, kurtosis;

    alglib::samplemoments(a, x.size(), mean, variance, skewness, kurtosis, alglib::xdefault);

    result["mean"] = mean;
    result["variance"] = variance;
    result["skewness"] = skewness;
    result["kurtosis"] = kurtosis;

    return result;
}

double rb_samplemean(Array x)
{
    auto a = ruby_array_to_real_1d_array(x);
    return alglib::samplemean(a, x.size());
}

double rb_samplevariance(Array x)
{
    auto a = ruby_array_to_real_1d_array(x);
    return alglib::samplevariance(a, x.size());
}

double rb_sampleskewness(Array x)
{
    auto a = ruby_array_to_real_1d_array(x);
    return alglib::sampleskewness(a, x.size());
}

double rb_samplekurtosis(Array x)
{
    auto a = ruby_array_to_real_1d_array(x);
    return alglib::samplekurtosis(a, x.size());
}

double rb_sampleadev(Array x)
{
    auto a = ruby_array_to_real_1d_array(x);
    double adev;
    alglib::sampleadev(a, x.size(), adev);
    return adev;
}

double rb_samplemedian(Array x)
{
    auto a = ruby_array_to_real_1d_array(x);
    double median;
    alglib::samplemedian(a, x.size(), median);
    return median;
}

double rb_samplepercentile(Array x, double p)
{
    auto a = ruby_array_to_real_1d_array(x);
    double v;
    alglib::samplepercentile(a, x.size(), p, v);
    return v;
}

double rb_cov2(Array x, Array y)
{
    check_size(x, y);
    auto a = ruby_array_to_real_1d_array(x);
    auto b = ruby_array_to_real_1d_array(y);
    return alglib::cov2(a, b, x.size());
}

double rb_pearsoncorr2(Array x, Array y)
{
    check_size(x, y);
    auto a = ruby_array_to_real_1d_array(x);
    auto b = ruby_array_to_real_1d_array(y);
    return alglib::pearsoncorr2(a, b, x.size());
}

double rb_spearmancorr2(Array x, Array y)
{
    check_size(x, y);
    auto a = ruby_array_to_real_1d_array(x);
    auto b = ruby_array_to_real_1d_array(y);
    return alglib::spearmancorr2(a, b, x.size());
}

// 2D array/matrix statistical functions

// Covariance matrix
Array rb_covm(Array x)
{
    auto a = ruby_array_to_real_2d_array(x);
    int n = a.rows();
    int m = a.cols();
    alglib::real_2d_array c;
    c.setlength(m, m);
    alglib::covm(a, n, m, c, alglib::xdefault);
    return real_2d_array_to_ruby_array(c);
}

Array rb_covm_with_size(Array x, int n, int m)
{
    auto a = ruby_array_to_real_2d_array(x);
    alglib::real_2d_array c;
    c.setlength(m, m);
    alglib::covm(a, n, m, c, alglib::xdefault);
    return real_2d_array_to_ruby_array(c);
}

// Pearson correlation matrix
Array rb_pearsoncorrm(Array x)
{
    auto a = ruby_array_to_real_2d_array(x);
    int n = a.rows();
    int m = a.cols();
    alglib::real_2d_array c;
    c.setlength(m, m);
    alglib::pearsoncorrm(a, n, m, c, alglib::xdefault);
    return real_2d_array_to_ruby_array(c);
}

Array rb_pearsoncorrm_with_size(Array x, int n, int m)
{
    auto a = ruby_array_to_real_2d_array(x);
    alglib::real_2d_array c;
    c.setlength(m, m);
    alglib::pearsoncorrm(a, n, m, c, alglib::xdefault);
    return real_2d_array_to_ruby_array(c);
}

// Spearman correlation matrix
Array rb_spearmancorrm(Array x)
{
    auto a = ruby_array_to_real_2d_array(x);
    int n = a.rows();
    int m = a.cols();
    alglib::real_2d_array c;
    c.setlength(m, m);
    alglib::spearmancorrm(a, n, m, c, alglib::xdefault);
    return real_2d_array_to_ruby_array(c);
}

Array rb_spearmancorrm_with_size(Array x, int n, int m)
{
    auto a = ruby_array_to_real_2d_array(x);
    alglib::real_2d_array c;
    c.setlength(m, m);
    alglib::spearmancorrm(a, n, m, c, alglib::xdefault);
    return real_2d_array_to_ruby_array(c);
}

// Cross-covariance matrix
Array rb_covm2(Array x, Array y)
{
    auto a = ruby_array_to_real_2d_array(x);
    auto b = ruby_array_to_real_2d_array(y);
    alglib::real_2d_array c;
    alglib::covm2(a, b, c);
    return real_2d_array_to_ruby_array(c);
}

Array rb_covm2_with_size(Array x, Array y, int n, int m1, int m2)
{
    auto a = ruby_array_to_real_2d_array(x);
    auto b = ruby_array_to_real_2d_array(y);
    alglib::real_2d_array c;
    c.setlength(m1, m2);
    alglib::covm2(a, b, n, m1, m2, c, alglib::xdefault);
    return real_2d_array_to_ruby_array(c);
}

// Pearson cross-correlation matrix
Array rb_pearsoncorrm2(Array x, Array y)
{
    auto a = ruby_array_to_real_2d_array(x);
    auto b = ruby_array_to_real_2d_array(y);
    alglib::real_2d_array c;
    alglib::pearsoncorrm2(a, b, c);
    return real_2d_array_to_ruby_array(c);
}

Array rb_pearsoncorrm2_with_size(Array x, Array y, int n, int m1, int m2)
{
    auto a = ruby_array_to_real_2d_array(x);
    auto b = ruby_array_to_real_2d_array(y);
    alglib::real_2d_array c;
    c.setlength(m1, m2);
    alglib::pearsoncorrm2(a, b, n, m1, m2, c, alglib::xdefault);
    return real_2d_array_to_ruby_array(c);
}

// Spearman cross-correlation matrix
Array rb_spearmancorrm2(Array x, Array y)
{
    auto a = ruby_array_to_real_2d_array(x);
    auto b = ruby_array_to_real_2d_array(y);
    alglib::real_2d_array c;
    alglib::spearmancorrm2(a, b, c);
    return real_2d_array_to_ruby_array(c);
}

Array rb_spearmancorrm2_with_size(Array x, Array y, int n, int m1, int m2)
{
    auto a = ruby_array_to_real_2d_array(x);
    auto b = ruby_array_to_real_2d_array(y);
    alglib::real_2d_array c;
    c.setlength(m1, m2);
    alglib::spearmancorrm2(a, b, n, m1, m2, c, alglib::xdefault);
    return real_2d_array_to_ruby_array(c);
}

Array rb_rankdata(Array xy)
{
    auto a = ruby_array_to_real_2d_array(xy);
    int npoints = a.rows();
    int nfeatures = a.cols();
    alglib::rankdata(a, npoints, nfeatures, alglib::xdefault);
    return real_2d_array_to_ruby_array(a);
}

Array rb_rankdata_with_size(Array xy, int npoints, int nfeatures)
{
    auto a = ruby_array_to_real_2d_array(xy);
    alglib::rankdata(a, npoints, nfeatures, alglib::xdefault);
    return real_2d_array_to_ruby_array(a);
}

Array rb_rankdatacentered(Array xy)
{
    auto a = ruby_array_to_real_2d_array(xy);
    int npoints = a.rows();
    int nfeatures = a.cols();
    alglib::rankdatacentered(a, npoints, nfeatures, alglib::xdefault);
    return real_2d_array_to_ruby_array(a);
}

Array rb_rankdatacentered_with_size(Array xy, int npoints, int nfeatures)
{
    auto a = ruby_array_to_real_2d_array(xy);
    alglib::rankdatacentered(a, npoints, nfeatures, alglib::xdefault);
    return real_2d_array_to_ruby_array(a);
}

// Helper function to generic statistical tests
template <typename Func, typename... Args>
Hash perform_test(Func test, const Args &...args)
{
    Hash result;
    double bothtails, lefttail, righttail;
    test(args..., bothtails, lefttail, righttail, alglib::xdefault);
    result["bothtails"] = bothtails;
    result["lefttail"] = lefttail;
    result["righttail"] = righttail;
    return result;
}

Hash rb_pearsoncorrelationsignificance(double r, alglib::ae_int_t n)
{
    return perform_test(alglib::pearsoncorrelationsignificance, r, n);
}

Hash rb_spearmanrankcorrelationsignificance(double r, alglib::ae_int_t n)
{
    return perform_test(alglib::spearmanrankcorrelationsignificance, r, n);
}

Hash rb_jarqueberatest(Array x)
{
    Hash result;
    auto a = ruby_array_to_real_1d_array(x);
    double p;
    alglib::jarqueberatest(a, x.size(), p);
    result["p"] = p;
    return result;
}

Hash rb_ftest(Array x, Array y)
{
    auto a = ruby_array_to_real_1d_array(x);
    auto b = ruby_array_to_real_1d_array(y);
    return perform_test(alglib::ftest, a, x.size(), b, y.size());
}

Hash rb_onesamplevariancetest(Array x, double variance)
{
    auto a = ruby_array_to_real_1d_array(x);
    return perform_test(alglib::onesamplevariancetest, a, x.size(), variance);
}

Hash rb_wilcoxonsignedranktest(Array x, double e)
{
    auto a = ruby_array_to_real_1d_array(x);
    return perform_test(alglib::wilcoxonsignedranktest, a, x.size(), e);
}

Hash rb_mannwhitneyutest(Array x, Array y)
{
    auto a = ruby_array_to_real_1d_array(x);
    auto b = ruby_array_to_real_1d_array(y);
    return perform_test(alglib::mannwhitneyutest, a, x.size(), b, y.size());
}

Hash rb_studentttest1(Array x, double mean)
{
    auto a = ruby_array_to_real_1d_array(x);
    return perform_test(alglib::studentttest1, a, x.size(), mean);
}

Hash rb_studentttest2(Array x, Array y)
{
    auto a = ruby_array_to_real_1d_array(x);
    auto b = ruby_array_to_real_1d_array(y);
    return perform_test(alglib::studentttest2, a, x.size(), b, y.size());
}

Hash rb_unequalvariancettest(Array x, Array y)
{
    auto a = ruby_array_to_real_1d_array(x);
    auto b = ruby_array_to_real_1d_array(y);
    return perform_test(alglib::unequalvariancettest, a, x.size(), b, y.size());
}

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
    const auto input = ruby_array_prefix_to_real_1d_array(values, size);
    return function(input, size, alglib::xdefault);
}

template <SampleOutput function>
double sample_output(Array values, Length n)
{
    const ae_int_t size = length(values, n);
    const auto input = ruby_array_prefix_to_real_1d_array(values, size);
    double result = 0;
    function(input, size, result, alglib::xdefault);
    return result;
}

template <PairScalar function>
double paired_statistic(Array x, Array y, Length n)
{
    if (!n)
    {
        check_size(x, y);
    }
    const ae_int_t size = length(x, n);
    const auto a = ruby_array_prefix_to_real_1d_array(x, size);
    const auto b = ruby_array_prefix_to_real_1d_array(y, size);
    return function(a, b, size, alglib::xdefault);
}

Hash moments(Array values, Length n)
{
    if (!n)
    {
        return rb_samplemoments(values);
    }
    if (*n < 0 || *n > values.size())
    {
        throw std::invalid_argument("requested prefix exceeds the input array size");
    }
    Array prefix(Rice::detail::protect(rb_ary_subseq, values.value(), 0L, static_cast<long>(*n)));
    return rb_samplemoments(prefix);
}

double percentile(Array values, double p, Length n)
{
    const ae_int_t size = length(values, n);
    const auto input = ruby_array_prefix_to_real_1d_array(values, size);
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
    const auto matrix = ruby_array_to_real_2d_array(values);
    real_2d_array result;
    function(matrix, dimension(n, matrix.rows()), dimension(m, matrix.cols()), result, alglib::xdefault);
    return real_2d_array_to_ruby_array(result);
}

template <CrossStat function>
Array cross_statistic(Array x, Array y, Length n, Length m1, Length m2)
{
    const auto a = ruby_array_to_real_2d_array(x);
    const auto b = ruby_array_to_real_2d_array(y);
    if (!n && a.rows() != b.rows())
    {
        throw std::invalid_argument("x and y must have the same number of rows when n is omitted");
    }
    const ae_int_t rows = dimension(n, std::min(a.rows(), b.rows()));
    real_2d_array result;
    function(a, b, rows, dimension(m1, a.cols()), dimension(m2, b.cols()), result, alglib::xdefault);
    return real_2d_array_to_ruby_array(result);
}

template <Rank rank>
Array rank_rows(Array values, Length n, Length m)
{
    Rice::detail::protect(rb_check_frozen, values.value());
    auto matrix = ruby_array_to_real_2d_array(values);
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

template <auto function>
Hash one_sample_test(Array values, double null_value, Length n)
{
    const ae_int_t size = length(values, n);
    const auto input = ruby_array_prefix_to_real_1d_array(values, size);
    return perform_test(function, input, size, null_value);
}

template <auto function>
Hash two_sample_test(Array x, Array y, Length n, Length m)
{
    const ae_int_t left = length(x, n);
    const ae_int_t right = length(y, m);
    const auto a = ruby_array_prefix_to_real_1d_array(x, left);
    const auto b = ruby_array_prefix_to_real_1d_array(y, right);
    return perform_test(function, a, left, b, right);
}

double jarque_bera(Array values, Length n)
{
    const ae_int_t size = length(values, n);
    const auto input = ruby_array_prefix_to_real_1d_array(values, size);
    double p = 0;
    alglib::jarqueberatest(input, size, p);
    return p;
}
}

void init_alglib_statistics(Module raw)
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
       .define_module_function("rankdatacentered", &rank_rows<alglib::rankdatacentered>, Arg("values"), n, m)
       .define_module_function("jarqueberatest", &jarque_bera, Arg("values"), n)
       .define_module_function("pearsoncorrelationsignificance", &rb_pearsoncorrelationsignificance)
       .define_module_function("spearmanrankcorrelationsignificance", &rb_spearmanrankcorrelationsignificance)
       .define_module_function("onesamplevariancetest", &one_sample_test<alglib::onesamplevariancetest>,
                               Arg("values"), Arg("variance"), n)
       .define_module_function("onesamplesigntest", &one_sample_test<alglib::onesamplesigntest>,
                               Arg("values"), Arg("median"), n)
       .define_module_function("wilcoxonsignedranktest", &one_sample_test<alglib::wilcoxonsignedranktest>,
                               Arg("values"), Arg("median"), n)
       .define_module_function("studentttest1", &one_sample_test<alglib::studentttest1>, Arg("values"), Arg("mean"), n)
       .define_module_function("studentttest2", &two_sample_test<alglib::studentttest2>, Arg("x"), Arg("y"), n, m)
       .define_module_function("unequalvariancettest", &two_sample_test<alglib::unequalvariancettest>,
                               Arg("x"), Arg("y"), n, m)
       .define_module_function("ftest", &two_sample_test<alglib::ftest>, Arg("x"), Arg("y"), n, m)
       .define_module_function("mannwhitneyutest", &two_sample_test<alglib::mannwhitneyutest>, Arg("x"), Arg("y"), n, m);
}
