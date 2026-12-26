#include "bindings.hpp"
#include "support/arrays.hpp"
#include "integration.h"
#include "support/reverse_communication.hpp"
#include <cmath>
#include <utility>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
struct IntegralProtocol
{
    using NativeState = alglib::autogkstate;

    static bool advance(NativeState &state)
    {
        return alglib::autogkiteration(state);
    }

    static Object request(const NativeState &state)
    {
        if (!state.needf)
        {
            throw std::runtime_error("unexpected AutoGK request");
        }
        Array query;
        query.push(state.x);
        query.push(state.xminusa);
        query.push(state.bminusx);
        return query;
    }

    static void reply(NativeState &state, Object value)
    {
        if (value.is_nil())
        {
            throw std::invalid_argument("a value is required for the outstanding request");
        }
        const double sample = Rice::detail::From_Ruby<double>().convert(value.value());
        if (!std::isfinite(sample))
        {
            throw std::invalid_argument("the integrand must return a finite value");
        }
        state.f = sample;
    }
};

using Integration = ReverseCommunication<IntegralProtocol>;

template <auto initialize, typename... Args>
Integration make_integration(Args... args)
{
    alglib::autogkstate state;
    initialize(args..., state, alglib::xdefault);
    return Integration(state);
}

void integrate(Integration &state, Object callback)
{
    state.solve(callback);
}

Object integration_iteration(Integration &state, Object reply)
{
    return state.iterate(reply);
}

Array integration_results(const Integration &state)
{
    double value = 0.0;
    alglib::autogkreport report;
    alglib::autogkresults(state.completed(), value, report);
    if (report.terminationtype > 0 && !std::isfinite(value))
    {
        report.terminationtype = -8;
    }
    Array result;
    if (report.terminationtype == -8)
    {
        result.push(Object(Qnil));
    }
    else
    {
        result.push(value);
    }
    result.push(std::move(report), true);
    return result;
}
}

void bind_adaptive_quadrature(Module raw)
{
    using Report = alglib::autogkreport;
    define_class_under<Integration>(raw, "AutoGKState");
    define_class_under<Report>(raw, "AutoGKReport")
        .define_method("terminationtype", [](const Report &report) { return report.terminationtype; })
        .define_method("nfev", [](const Report &report) { return report.nfev; })
        .define_method("nintervals", [](const Report &report) { return report.nintervals; });

    raw.define_module_function("autogksmooth", &make_integration<alglib::autogksmooth, double, double>)
       .define_module_function("autogksmoothw", &make_integration<alglib::autogksmoothw, double, double, double>)
       .define_module_function("autogksingular", &make_integration<alglib::autogksingular, double, double, double, double>)
       .define_module_function("autogkiteration", &integration_iteration, Arg("state"), Arg("value") = Object(Qnil))
       .define_module_function("autogkintegrate", &integrate)
       .define_module_function("autogkresults", &integration_results);
}
}
