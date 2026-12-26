#pragma once

#include "support/numerical_results.hpp"

#include "optimization.h"
#include "support/arrays.hpp"
#include "support/reverse_communication.hpp"
#include <limits>

namespace ruby_alglib::iterative_optimizer
{
using namespace Rice;
using alglib::ae_int_t;
using alglib::real_1d_array;
using Length = std::optional<ae_int_t>;
using Output = std::optional<Array>;
constexpr auto element_limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));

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

template <typename Solver, typename Evaluate>
void drive_with_progress(Solver &solver, Object progress, Evaluate evaluate)
{
    solver.drive([&](Object request) -> Object {
        const Array query(request);
        if (query[0].value() != Symbol("progress").value())
        {
            return evaluate(query);
        }
        if (!progress.is_nil())
        {
            progress.call("call", Object(query[1]), Object(query[2]));
        }
        return Object(Qnil);
    });
}

template <typename Solver, typename Report, auto function>
Array results(Solver &solver, Output output = {})
{
    const auto &native = solver.completed();
    real_1d_array point;
    Report report;
    function(native.state, point, report, alglib::xdefault);
    return numerical_result(report, finite_vector(point), [&] {
        return output ? write_vector_buffer(*output, point) : to_ruby(point);
    });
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
