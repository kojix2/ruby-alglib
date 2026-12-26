#include "bindings.hpp"
#include "dataanalysis.h"
#include "support/arrays.hpp"
#include <algorithm>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using Length = std::optional<ae_int_t>;
using MovingAverage = void (*)(real_1d_array &, ae_int_t, ae_int_t, alglib::xparams);

template <MovingAverage filter>
Array moving_average(Array values, ae_int_t window, Length n)
{
    if (window < 1)
    {
        throw std::invalid_argument("filter window size must be positive");
    }
    Rice::detail::protect(rb_check_frozen, values.value());
    const auto size = n.value_or(values.size());
    auto native = real_vector(values, size);
    // A longer window uses the same points as the full input. Limit LRMA's native workspace.
    filter(native, size, std::min(window, std::max<ae_int_t>(1, size)), alglib::xdefault);
    return write_vector_buffer(values, native);
}

Array exponential_average(Array values, double alpha, Length n)
{
    Rice::detail::protect(rb_check_frozen, values.value());
    const auto size = n.value_or(values.size());
    auto native = real_vector(values, size);
    alglib::filterema(native, size, alpha);
    return write_vector_buffer(values, native);
}
}

void bind_time_series_filters(Module raw)
{
    const Arg values("values"), window("window");
    raw.define_module_function("filtersma", &moving_average<alglib::filtersma>, values, window, Arg("n") = Length{})
       .define_module_function("filterlrma", &moving_average<alglib::filterlrma>, values, window, Arg("n") = Length{})
       .define_module_function("filterema", &exponential_average, values, Arg("alpha"), Arg("n") = Length{});
}
}
