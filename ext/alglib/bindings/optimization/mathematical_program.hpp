#pragma once

#include "linear_algebra/sparse_inputs.hpp"
#include "optimization.h"
#include "support/arrays.hpp"
#include <limits>

namespace ruby_alglib::mathematical_program
{
using namespace Rice;
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::real_2d_array;
using alglib::sparsematrix;
using Length = std::optional<ae_int_t>;
constexpr auto element_limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));

template <typename Native>
struct Program
{
    Native native;
    ae_int_t variables;
    bool solved = false;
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
    state.solved = false;
    return function(state.native, args..., alglib::xdefault);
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
    Array result;
    result.push(output ? write_vector_buffer(*output, solution) : to_ruby(solution));
    result.push(std::move(report), true);
    return result;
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

template <typename State, auto function>
void set_linear_signed(State &state, Array matrix, Array kinds, Length rows)
{
    const auto count = rows.value_or(matrix.size());
    configure<State, function>(state, real_matrix(matrix, count, state.variables + 1), integer_vector(kinds, count), count);
}

template <typename State, auto function>
void set_linear_dense(State &state, Array matrix, Array lower, Array upper, Length rows)
{
    const auto count = rows.value_or(matrix.size());
    configure<State, function>(state, real_matrix(matrix, count, state.variables),
                               real_vector(lower, count), real_vector(upper, count), count);
}

template <typename State, auto function>
void set_linear_sparse(State &state, const sparsematrix &matrix, Array lower, Array upper, Length rows)
{
    const auto count = rows.value_or(alglib::sparsegetnrows(matrix));
    if (count > 0)
    {
        require_initialized_crs(matrix);
    }
    configure<State, function>(state, matrix, real_vector(lower, count), real_vector(upper, count), count);
}

template <typename State, auto function>
void add_linear_dense(State &state, Array coefficients, double lower, double upper)
{
    configure<State, function>(state, real_vector(coefficients, state.variables), lower, upper);
}

template <typename State, auto function>
void add_linear_sparse(State &state, Array indices, Array coefficients, double lower, double upper, Length count)
{
    const auto n = count.value_or(indices.size());
    const auto index = integer_vector(indices, n);
    for (ae_int_t i = 0; i < n; ++i)
    {
        if (index[i] < 0 || index[i] >= state.variables)
        {
            throw std::invalid_argument("constraint coefficient index is outside the optimization dimension");
        }
    }
    configure<State, function>(state, index, real_vector(coefficients, n), n, lower, upper);
}
}
