#include "bindings.hpp"
#include "dataanalysis.h"
#include "support/arrays.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::real_2d_array;
using Length = std::optional<ae_int_t>;

template <typename Result, void (*function)(const real_2d_array &, ae_int_t, ae_int_t, ae_int_t, Result &, alglib::xparams)>
Array discriminate(Array samples, ae_int_t classes, Length n, Length variables)
{
    constexpr auto limit = std::numeric_limits<ae_int_t>::max();
    if (classes < 2 || (variables && (*variables < 1 || *variables == limit)))
    {
        throw std::invalid_argument("Fisher LDA requires at least two possible classes and one feature");
    }
    Length columns;
    if (variables)
    {
        columns = *variables + 1;
    }
    auto dataset = real_matrix(samples, n, columns);
    const auto rows = n.value_or(dataset.rows());
    const auto features = variables.value_or(dataset.cols() - 1);
    if (features < 1)
    {
        throw std::invalid_argument("each labeled row must include at least one feature");
    }
    if (features > (limit - 64) / (sizeof(double) + 64) / features)
    {
        throw std::range_error("Fisher LDA matrix exceeds the native storage range");
    }

    // ALGLIB divides by each class size. Compact the labels so absent classes add no zero divisors.
    std::unordered_map<ae_int_t, ae_int_t> observed;
    for (ae_int_t row = 0; row < rows; ++row)
    {
        for (ae_int_t feature = 0; feature < features; ++feature)
        {
            if (!std::isfinite(dataset[row][feature]))
            {
                throw std::invalid_argument("Fisher LDA features must be finite");
            }
        }
        const auto label = std::floor(dataset[row][features] + 0.5);
        if (!(label >= 0.0 && static_cast<long double>(label) < static_cast<long double>(classes)))
        {
            throw std::invalid_argument("class label is outside the declared range");
        }
        const auto position = observed.try_emplace(static_cast<ae_int_t>(label), observed.size()).first;
        dataset[row][features] = static_cast<double>(position->second);
    }
    const auto present = static_cast<ae_int_t>(observed.size());
    Result result;
    function(dataset, present < 2 ? 0 : rows, features, std::max<ae_int_t>(2, present), result, alglib::xdefault);
    return to_ruby(result);
}
}

void bind_fisher_discriminant(Module raw)
{
    const Arg samples("samples"), classes("classes");
    raw.define_module_function("fisherlda", &discriminate<real_1d_array, alglib::fisherlda>,
                               samples, classes, Arg("n") = Length{}, Arg("variables") = Length{})
       .define_module_function("fisherldan", &discriminate<real_2d_array, alglib::fisherldan>,
                               samples, classes, Arg("n") = Length{}, Arg("variables") = Length{});
}
}
