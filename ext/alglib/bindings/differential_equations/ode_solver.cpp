#include "bindings.hpp"
#include "support/arrays.hpp"
#include "diffequations.h"
#include "support/reverse_communication.hpp"
#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using Length = std::optional<ae_int_t>;

struct OdeProtocol
{
    using NativeState = alglib::odesolverstate;

    static bool advance(NativeState &state)
    {
        return alglib::odesolveriteration(state);
    }

    static Object request(const NativeState &state)
    {
        if (!state.needdy)
        {
            throw std::runtime_error("unexpected ODE solver request");
        }
        Array query;
        query.push(to_ruby(state.y));
        query.push(state.x);
        return query;
    }

    static void reply(NativeState &state, Object value)
    {
        if (value.rb_type() != RUBY_T_ARRAY)
        {
            throw std::invalid_argument("the derivative must return an array");
        }
        const Array derivatives(value);
        const ae_int_t count = state.dy.length();
        if (derivatives.size() != count)
        {
            throw std::invalid_argument("the derivative must return one value for each state variable");
        }
        const auto values = real_vector(derivatives);
        const auto *first = values.getcontent();
        if (!std::all_of(first, first + count, [](double entry) { return std::isfinite(entry); }))
        {
            throw std::invalid_argument("the derivative must return finite values");
        }
        std::copy_n(first, count, state.dy.getcontent());
    }
};

using Ode = ReverseCommunication<OdeProtocol>;

Ode rkck(Array initial, Array points, double tolerance, double step, Length variables, Length samples)
{
    const ae_int_t n = variables.value_or(initial.size());
    const ae_int_t m = samples.value_or(points.size());
    auto y = real_vector(initial, n);
    auto x = real_vector(points, m);
    alglib::odesolverstate state;
    alglib::odesolverrkck(y, x, tolerance, step, state);
    return Ode(state);
}

void solve(Ode &state, Object callback)
{
    state.solve(callback);
}

Object iteration(Ode &state, Object response)
{
    return state.iterate(response);
}

Array results(const Ode &state)
{
    ae_int_t count = 0;
    alglib::real_1d_array points;
    alglib::real_2d_array solution;
    alglib::odesolverreport report;
    alglib::odesolverresults(state.completed(), count, points, solution, report);
    Array result;
    result.push(to_ruby(points));
    result.push(to_ruby(solution));
    result.push(std::move(report), true);
    return result;
}
}

void bind_ode_solver(Module raw)
{
    using Report = alglib::odesolverreport;
    define_class_under<Ode>(raw, "ODESolverState");
    define_class_under<Report>(raw, "ODESolverReport")
        .define_method("nfev", [](const Report &report) { return report.nfev; })
        .define_method("terminationtype", [](const Report &report) { return report.terminationtype; });

    raw.define_module_function("odesolverrkck", &rkck, Arg("initial"), Arg("points"), Arg("tolerance"),
                               Arg("step") = 0.0, Arg("variables") = Length{}, Arg("samples") = Length{})
       .define_module_function("odesolveriteration", &iteration, Arg("state"), Arg("derivative") = Object(Qnil))
       .define_module_function("odesolversolve", &solve)
       .define_module_function("odesolverresults", &results);
}

}
