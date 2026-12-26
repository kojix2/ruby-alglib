#pragma once

#include "optimization/iterative/iterative_optimizer.hpp"
#include <cmath>

namespace ruby_alglib::scalar_optimizer
{
using namespace iterative_optimizer;

inline double finite_real(Object value)
{
    if (value.is_nil())
    {
        throw std::invalid_argument("an objective value is required");
    }
    const auto converted = Rice::detail::From_Ruby<double>().convert(value.value());
    if (!std::isfinite(converted))
    {
        throw std::invalid_argument("objective values must be finite");
    }
    return converted;
}

inline real_1d_array objective_gradient(Object response, ae_int_t variables, double &value)
{
    if (!RB_TYPE_P(response.value(), RUBY_T_ARRAY))
    {
        throw std::invalid_argument("the objective must return [value, gradient]");
    }
    const Array pair(response);
    if (pair.size() != 2 || !RB_TYPE_P(pair[1].value(), RUBY_T_ARRAY))
    {
        throw std::invalid_argument("the objective must return [value, gradient]");
    }
    const auto input = Array(pair[1]);
    if (input.size() != variables)
    {
        throw std::invalid_argument("the gradient length must equal the number of variables");
    }
    auto gradient = real_vector(input);
    for (ae_int_t i = 0; i < variables; ++i)
    {
        if (!std::isfinite(gradient[i]))
        {
            throw std::invalid_argument("gradient entries must be finite");
        }
    }
    value = finite_real(pair[0]);
    return gradient;
}

template <typename Native, auto iteration, bool value_requests = true>
struct Protocol
{
    struct NativeState
    {
        Native state;
        ae_int_t variables;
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
        else if (state.needfg)
        {
            request.push(Symbol("gradient"));
        }
        else
        {
            if constexpr (value_requests)
            {
                if (!state.needf)
                {
                    throw std::runtime_error("unexpected optimizer request");
                }
                request.push(Symbol("value"));
            }
            else
            {
                throw std::runtime_error("unexpected optimizer request");
            }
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
        if (state.needfg)
        {
            double value;
            const auto gradient = objective_gradient(response, optimizer.variables, value);
            state.f = value;
            for (ae_int_t i = 0; i < optimizer.variables; ++i)
            {
                state.g.ptr.p_double[i] = gradient[i];
            }
            return;
        }
        state.f = finite_real(response);
    }
};

template <typename Solver>
void optimize(Solver &solver, Object objective, Object progress)
{
    if (!objective.respond_to("call") || (!progress.is_nil() && !progress.respond_to("call")))
    {
        throw std::invalid_argument("objective and optional progress must respond to call");
    }
    drive_with_progress(solver, progress, [&](const Array &query) {
        return objective.call("call", Object(query[1]));
    });
}
}
