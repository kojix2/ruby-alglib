#pragma once

#include "optimization.h"
#include "support/numerical_results.hpp"
#include <limits>

namespace ruby_alglib::mathematical_program
{
using namespace Rice;
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::real_2d_array;
using Length = std::optional<ae_int_t>;
constexpr auto element_limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));

template <typename Native>
struct Program
{
    Native native;
    ae_int_t variables;
    bool solved = false;

    template <typename Change>
    decltype(auto) configure(Change change)
    {
        solved = false;
        return change(native);
    }
};

template <typename State, auto function>
State create(ae_int_t n)
{
    if (n >= element_limit)
    {
        throw std::range_error("optimization dimension exceeds native storage");
    }
    State state{{}, n};
    function(n, state.native, alglib::xdefault);
    return state;
}

template <typename State, auto function, typename... Args>
decltype(auto) configure(State &state, Args... args)
{
    return state.configure([&](auto &native) { return function(native, args..., alglib::xdefault); });
}

template <typename State, auto function>
void optimize(State &state)
{
    state.solved = false;
    function(state.native, alglib::xdefault);
    state.solved = true;
}

template <typename State, typename Report, auto function>
Array results(State &state, std::optional<Array> output = {})
{
    if (!state.solved)
    {
        throw std::runtime_error("optimization results require a completed solve");
    }
    real_1d_array solution;
    Report report;
    function(state.native, solution, report, alglib::xdefault);
    return numerical_result(report, std::isfinite(report.f) && finite_vector(solution), [&] {
        return output ? write_vector_buffer(*output, solution) : to_ruby(solution);
    });
}

template <typename State, typename Report, auto function>
Array results_fresh(State &state)
{
    return results<State, Report, function>(state);
}

template <typename State, typename Report, auto function>
Array results_buffer(State &state, Array output)
{
    return results<State, Report, function>(state, output);
}

template <typename State, auto function>
void set_vector(State &state, Array values)
{
    configure<State, function>(state, real_vector(values, state.variables));
}

template <typename State, auto function>
void set_bounds(State &state, Array lower, Array upper)
{
    const auto n = state.variables;
    configure<State, function>(state, real_vector(lower, n), real_vector(upper, n));
}
}
