#pragma once

#include "optimization/iterative/iterative_optimizer.hpp"
#include "optimization/iterative/vector_evaluation.hpp"
#include <algorithm>

namespace ruby_alglib::vector_optimizer
{
using namespace iterative_optimizer;
using namespace vector_evaluation;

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
    check_callbacks(evaluation, jacobian, progress);
    drive_with_progress(solver, progress, [&](const Array &query) {
        const Object point = query[1];
        if (query[0].value() == Symbol("jacobian").value())
        {
            return (jacobian.is_nil() ? evaluation : jacobian).call("call", point);
        }
        return values_only(evaluation.call("call", point));
    });
}
}
