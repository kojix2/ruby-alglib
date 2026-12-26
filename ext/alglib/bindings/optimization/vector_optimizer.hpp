#pragma once

#include "optimization/scalar_optimizer.hpp"
#include <algorithm>
#include <limits>

namespace ruby_alglib::vector_optimizer
{
using namespace scalar_optimizer;
using alglib::integer_1d_array;
using alglib::real_2d_array;
constexpr auto element_limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));

inline Array require_array(Object input, ae_int_t size, const char *message)
{
    if (!RB_TYPE_P(input.value(), RUBY_T_ARRAY) || Array(input).size() != size)
    {
        throw std::invalid_argument(message);
    }
    return Array(input);
}

inline real_1d_array finite_values(Object response, ae_int_t size)
{
    const auto values = require_array(response, size, "the evaluation must return one value per function");
    auto result = real_vector(values);
    for (ae_int_t i = 0; i < size; ++i)
    {
        if (!std::isfinite(result[i]))
        {
            throw std::invalid_argument("evaluation values must be finite");
        }
    }
    return result;
}

struct Evaluation
{
    real_1d_array values;
    real_2d_array jacobian;
};

inline Evaluation finite_jacobian(Object response, ae_int_t variables, ae_int_t functions)
{
    const auto pair = require_array(response, 2, "the evaluation must return [values, jacobian]");
    const auto values = finite_values(pair[0], functions);
    const auto rows = require_array(pair[1], functions, "the Jacobian needs one row per function");
    const auto jacobian = real_matrix(rows);
    if (jacobian.cols() != variables)
    {
        throw std::invalid_argument("the Jacobian needs one column per variable");
    }
    for (ae_int_t i = 0; i < functions; ++i)
    {
        for (ae_int_t j = 0; j < variables; ++j)
        {
            if (!std::isfinite(jacobian[i][j]))
            {
                throw std::invalid_argument("Jacobian entries must be finite");
            }
        }
    }
    return {values, jacobian};
}

inline Object values_only(Object response)
{
    if (RB_TYPE_P(response.value(), RUBY_T_ARRAY))
    {
        const Array values(response);
        if (values.size() == 2 && RB_TYPE_P(values[0].value(), RUBY_T_ARRAY))
        {
            return values[0];
        }
    }
    return response;
}

template <typename Native, auto iteration>
struct Protocol
{
    struct NativeState
    {
        Native state;
        ae_int_t variables;
        ae_int_t functions;
    };

    static bool advance(NativeState &optimizer)
    {
        return iteration(optimizer.state, alglib::xdefault);
    }

    static Object request(const NativeState &optimizer)
    {
        const auto &state = *optimizer.state.c_ptr();
        Array request;
        if (state.xupdated)
        {
            request.push(Symbol("progress"));
        }
        else if (state.needfij)
        {
            request.push(Symbol("jacobian"));
        }
        else if (state.needfi)
        {
            request.push(Symbol("values"));
        }
        else
        {
            throw std::runtime_error("unexpected vector optimizer request");
        }

        request.push(to_ruby(state.x, optimizer.variables));
        if (state.xupdated)
        {
            request.push(state.f);
        }
        return request;
    }

    static void reply(NativeState &optimizer, Object response)
    {
        auto &state = *optimizer.state.c_ptr();
        if (state.xupdated)
        {
            if (!response.is_nil())
            {
                throw std::invalid_argument("progress notifications do not accept a reply");
            }
            return;
        }
        const auto m = optimizer.functions;
        if (state.needfij)
        {
            const auto data = finite_jacobian(response, optimizer.variables, m);
            for (ae_int_t i = 0; i < m; ++i)
            {
                state.fi.ptr.p_double[i] = data.values[i];
                std::copy_n(data.jacobian[i], optimizer.variables, state.j.ptr.pp_double[i]);
            }
        }
        else
        {
            const auto values = finite_values(response, m);
            std::copy_n(values.getcontent(), m, state.fi.ptr.p_double);
        }
    }
};

template <typename Solver>
void optimize(Solver &solver, Object evaluation, Object jacobian, Object progress)
{
    if (!evaluation.respond_to("call") || (!jacobian.is_nil() && !jacobian.respond_to("call")) ||
        (!progress.is_nil() && !progress.respond_to("call")))
    {
        throw std::invalid_argument("evaluation and optional Jacobian and progress arguments must respond to call");
    }
    solver.drive([&](Object request) -> Object {
        const Array query(request);
        const Object point = query[1];
        if (query[0].value() == Symbol("progress").value())
        {
            if (!progress.is_nil())
            {
                progress.call("call", point, Object(query[2]));
            }
            return Object(Qnil);
        }
        if (query[0].value() == Symbol("jacobian").value())
        {
            return (jacobian.is_nil() ? evaluation : jacobian).call("call", point);
        }
        return values_only(evaluation.call("call", point));
    });
}
}
