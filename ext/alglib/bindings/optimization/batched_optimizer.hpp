#pragma once

#include "optimization/vector_optimizer.hpp"
#include <csetjmp>

namespace ruby_alglib::batched_optimizer
{
using alglib_impl::rcommstate;

Rice::Object request(const rcommstate &state);
void reply(rcommstate &state, Rice::Object response);

struct NativeEnvironment
{
    alglib_impl::ae_state state;

    NativeEnvironment() { alglib_impl::ae_state_init(&state); }
    ~NativeEnvironment() { alglib_impl::ae_state_clear(&state); }
};

template <auto select_protocol, typename Native>
void start_protocol(Native &optimizer)
{
    NativeEnvironment environment;
    jmp_buf jump;
    if (setjmp(jump))
    {
        throw alglib::ap_error(environment.state.error_msg);
    }
    alglib_impl::ae_state_set_break_jump(&environment.state, &jump);
    select_protocol(optimizer.c_ptr(), &environment.state);
}

template <typename Native, auto iteration>
struct Protocol
{
    struct NativeState
    {
        Native state;
        alglib::ae_int_t variables;
    };

    static bool advance(NativeState &native)
    {
        return iteration(native.state, alglib::xdefault);
    }

    static Rice::Object request(const NativeState &native)
    {
        return batched_optimizer::request(native.state.c_ptr()->rcommv2);
    }

    static void reply(NativeState &native, Rice::Object response)
    {
        batched_optimizer::reply(native.state.c_ptr()->rcommv2, response);
    }
};

template <typename Solver>
void optimize(Solver &solver, Rice::Object evaluation, Rice::Object jacobian, Rice::Object progress)
{
    using namespace Rice;
    if (!evaluation.respond_to("call") || (!jacobian.is_nil() && !jacobian.respond_to("call")) ||
        (!progress.is_nil() && !progress.respond_to("call")))
    {
        throw std::invalid_argument("evaluation and optional Jacobian and progress arguments must respond to call");
    }
    solver.drive([&](Object request) -> Object {
        const Array query(request);
        const auto kind = query[0].value();
        if (kind == Symbol("progress").value())
        {
            if (!progress.is_nil())
            {
                progress.call("call", Object(query[1]), Object(query[2]));
            }
            return Object(Qnil);
        }

        const bool values_requested = kind == Symbol("values").value();
        const auto callback = !values_requested && !jacobian.is_nil() ? jacobian : evaluation;
        const Array points(query[1]);
        const Object parameters = query[2];
        const bool has_parameters = !parameters.is_nil();
        Array data;
        for (long i = 0; i < points.size(); ++i)
        {
            const Object point = points[i];
            const auto evaluated = has_parameters ? callback.call("call", point, Object(Array(parameters)[i]))
                                                   : callback.call("call", point);
            data.push(values_requested ? vector_optimizer::values_only(evaluated) : evaluated);
        }
        return data;
    });
}
}
