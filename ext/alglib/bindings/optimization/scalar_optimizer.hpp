#pragma once

#include "optimization.h"
#include "support/arrays.hpp"
#include "support/reverse_communication.hpp"
#include <cmath>

namespace ruby_alglib::scalar_optimizer
{
using namespace Rice;
using alglib::ae_int_t;
using alglib::real_1d_array;
using Length = std::optional<ae_int_t>;
using Output = std::optional<Array>;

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

template <typename Solver, auto function, typename... Arguments>
void configure(Solver &solver, Arguments... args)
{
    solver.configure([&](auto &native) { function(native.state, args..., alglib::xdefault); });
}

template <typename Solver, auto function>
void configure_vector(Solver &solver, Array values)
{
    solver.configure([&](auto &native) {
        function(native.state, real_vector(values, native.variables), alglib::xdefault);
    });
}

template <typename Solver, typename Native,
          void (*function)(ae_int_t, const real_1d_array &, Native &, alglib::xparams)>
Solver create(Array initial, Length dimensions)
{
    const auto n = dimensions.value_or(initial.size());
    typename Solver::NativeState state{Native{}, n};
    function(n, real_vector(initial, n), state.state, alglib::xdefault);
    return Solver(state);
}

template <typename Solver, typename Native,
          void (*function)(ae_int_t, const real_1d_array &, double, Native &, alglib::xparams)>
Solver create_finite_differences(Array initial, double step, Length dimensions)
{
    const auto n = dimensions.value_or(initial.size());
    typename Solver::NativeState state{Native{}, n};
    function(n, real_vector(initial, n), step, state.state, alglib::xdefault);
    return Solver(state);
}

template <typename Solver, auto function>
void configure_bounds(Solver &solver, Array lower, Array upper)
{
    solver.configure([&](auto &native) {
        function(native.state, real_vector(lower, native.variables), real_vector(upper, native.variables), alglib::xdefault);
    });
}

template <typename Solver>
Object iterate(Solver &solver, Object reply)
{
    return solver.iterate(reply);
}

template <typename Solver, auto function>
void restart(Solver &solver, Array initial)
{
    solver.restart([&](auto &native) {
        function(native.state, real_vector(initial, native.variables), alglib::xdefault);
    });
}

template <typename Solver, auto function>
void terminate(Solver &solver)
{
    solver.notify([](auto &native) { function(native.state, alglib::xdefault); });
}

template <typename Solver>
void optimize(Solver &solver, Object objective, Object progress)
{
    if (!objective.respond_to("call") || (!progress.is_nil() && !progress.respond_to("call")))
    {
        throw std::invalid_argument("objective and optional progress must respond to call");
    }
    solver.drive([&](Object request) -> Object {
        const Array query(request);
        if (query[0].value() == Symbol("progress").value())
        {
            if (!progress.is_nil())
            {
                progress.call("call", Object(query[1]), Object(query[2]));
            }
            return Object(Qnil);
        }
        return objective.call("call", Object(query[1]));
    });
}

template <typename Solver, typename Report, auto function>
Array results(Solver &solver, Output output = {})
{
    const auto &native = solver.completed();
    real_1d_array point;
    Report report;
    function(native.state, point, report, alglib::xdefault);
    Array result;
    result.push(output ? write_vector_buffer(*output, point) : to_ruby(point));
    result.push(std::move(report), true);
    return result;
}

template <typename Solver, typename Report, auto function>
Array results_fresh(Solver &solver)
{
    return results<Solver, Report, function>(solver);
}

template <typename Solver, typename Report, auto function>
Array results_buffer(Solver &solver, Array output)
{
    return results<Solver, Report, function>(solver, output);
}

template <typename Solver, auto function>
alglib::optguardreport guard_report(Solver &solver)
{
    return solver.read_completed([](auto &native) {
        alglib::optguardreport report;
        function(native.state, report, alglib::xdefault);
        return report;
    });
}

template <typename Solver, typename Report, auto function>
Array guard_details(Solver &solver)
{
    return solver.read_completed([](auto &native) {
        Report short_step, long_step;
        function(native.state, short_step, long_step, alglib::xdefault);
        Array result;
        result.push(std::move(short_step), true);
        result.push(std::move(long_step), true);
        return result;
    });
}

template <typename Report>
auto define_report(Module raw, const char *name)
{
    return define_class_under<Report>(raw, name)
        .define_method("terminationtype", [](const Report &report) { return report.terminationtype; })
        .define_method("iterationscount", [](const Report &report) { return report.iterationscount; })
        .define_method("nfev", [](const Report &report) { return report.nfev; });
}
}
