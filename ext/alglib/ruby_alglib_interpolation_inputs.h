#pragma once

#include "alglib_converters.h"
#include <optional>

namespace interpolation_inputs
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using Length = std::optional<ae_int_t>;

struct Grid
{
    real_1d_array x;
    real_1d_array y;
    ae_int_t size;
};

inline Grid read_grid(Array x, Array y, Length n)
{
    if (!n && x.size() != y.size())
    {
        throw std::invalid_argument("x and y must have equal lengths when n is omitted");
    }
    const ae_int_t size = n.value_or(x.size());
    return {ruby_array_prefix_to_real_1d_array(x, size),
            ruby_array_prefix_to_real_1d_array(y, size), size};
}

inline real_1d_array read_weights(Array values, const Grid &grid, Length n)
{
    if (!n && values.size() != grid.size)
    {
        throw std::invalid_argument("weights must have the same length as x and y when n is omitted");
    }
    return ruby_array_prefix_to_real_1d_array(values, grid.size);
}

inline alglib::integer_1d_array read_constraint_orders(Array orders, const Grid &constraints, Length k)
{
    if ((!k && orders.size() != constraints.size) || orders.size() < constraints.size)
    {
        throw std::invalid_argument("one derivative order is required for each constraint");
    }
    Array prefix(Rice::detail::protect(rb_ary_subseq, orders.value(), 0L, static_cast<long>(constraints.size)));
    return ruby_array_to_integer_1d_array(prefix);
}

template <typename Report>
Data_Type<Report> define_fit_report(Module raw, const char *name)
{
    return define_class_under<Report>(raw, name)
        .define_method("terminationtype", [](const Report &rep) { return rep.terminationtype; })
        .define_method("taskrcond", [](const Report &rep) { return rep.taskrcond; })
        .define_method("rmserror", [](const Report &rep) { return rep.rmserror; })
        .define_method("avgerror", [](const Report &rep) { return rep.avgerror; })
        .define_method("avgrelerror", [](const Report &rep) { return rep.avgrelerror; })
        .define_method("maxerror", [](const Report &rep) { return rep.maxerror; });
}
}
