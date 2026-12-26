#pragma once

#include "ap.h"
#include <tuple>
#include <type_traits>
#include <utility>

namespace ruby_alglib
{
// Adapt an ALGLIB function with a trailing xparams to a Ruby-callable signature.
template <auto Function>
struct DefaultParameters;

template <typename Result, typename... Args, Result (*Function)(Args...)>
struct DefaultParameters<Function>
{
    using Arguments = std::tuple<Args...>;
    static_assert(std::is_same_v<std::tuple_element_t<sizeof...(Args) - 1, Arguments>, alglib::xparams>);

    template <std::size_t... Indices>
    static constexpr auto adapt(std::index_sequence<Indices...>)
    {
        return +[](std::tuple_element_t<Indices, Arguments>... args) -> Result {
            return Function(args..., alglib::xdefault);
        };
    }

    static constexpr auto call = adapt(std::make_index_sequence<sizeof...(Args) - 1>{});
};

template <auto Function>
constexpr auto with_default_parameters()
{
    return DefaultParameters<Function>::call;
}
}
