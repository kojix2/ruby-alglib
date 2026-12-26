#include "bindings.hpp"
#include "dataanalysis.h"
#include "support/arrays.hpp"
#include <cmath>
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::integer_1d_array;
using alglib::real_1d_array;
using Length = std::optional<ae_int_t>;

struct Samples
{
    real_1d_array values;
    integer_1d_array labels;
};

Samples read_samples(Array values, Array labels, Length count)
{
    if (!count && values.size() != labels.size())
    {
        throw std::invalid_argument("one class label is required for each attribute value");
    }
    const auto n = count.value_or(values.size());
    Samples result{real_vector(values, n), integer_vector(labels, n)};
    for (ae_int_t i = 0; i < n; ++i)
    {
        if (!std::isfinite(result.values[i]))
        {
            throw std::invalid_argument("split attributes must be finite");
        }
    }
    return result;
}

Array split(Array values, Array labels, Length count)
{
    const auto data = read_samples(values, labels, count);
    ae_int_t info = 0;
    double threshold = 0.0, pal = 0.0, pbl = 0.0, par = 0.0, pbr = 0.0, cve = 0.0;
    alglib::dsoptimalsplit2(data.values, data.labels, data.values.length(), info, threshold, pal, pbl, par, pbr, cve);
    Array result;
    result.push(info);
    result.push(threshold);
    result.push(pal);
    result.push(pbl);
    result.push(par);
    result.push(pbr);
    result.push(cve);
    return result;
}

Array fast_split(Array values, Array labels, ae_int_t classes, double alpha, Length count)
{
    if (!(alpha >= 0.0 && alpha <= 1.0))
    {
        throw std::invalid_argument("split centering factor must be between zero and one");
    }
    constexpr auto max_classes = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(2 * sizeof(ae_int_t));
    if (classes > max_classes)
    {
        throw std::range_error("split class count exceeds the native storage range");
    }
    auto data = read_samples(values, labels, count);
    const auto n = data.values.length();
    integer_1d_array ties, totals, scratch_indices;
    real_1d_array scratch_values;
    if (n > 0 && classes >= 2)
    {
        ties.setlength(n + 1);
        totals.setlength(2 * classes);
        scratch_indices.setlength(n);
        scratch_values.setlength(n);
    }
    ae_int_t info = 0;
    double threshold = 0.0, rms = 0.0, cv_rms = 0.0;
    alglib::dsoptimalsplit2fast(data.values, data.labels, ties, totals, scratch_values, scratch_indices,
                                n, classes, alpha, info, threshold, rms, cv_rms);
    Array result;
    result.push(info);
    result.push(threshold);
    result.push(rms);
    result.push(cv_rms);
    result.push(to_ruby(data.values));
    result.push(to_ruby(data.labels));
    return result;
}
}

void bind_decision_splits(Module raw)
{
    const Arg values("values"), labels("labels");
    raw.define_module_function("dsoptimalsplit2", &split, values, labels, Arg("n") = Length{})
       .define_module_function("dsoptimalsplit2fast", &fast_split, values, labels, Arg("classes"),
                               Arg("alpha") = 0.05, Arg("n") = Length{});
}
}
