#include "alglib_converters.h"
#include "optimization.h"
#include <exception>
#include <optional>

namespace
{
using alglib::ae_int_t;
using OptimizerLength = std::optional<ae_int_t>;

struct LbfgsState
{
    alglib::minlbfgsstate native;
    bool finite_differences = false;
    bool running = false;
    bool needs_restart = false;
    bool has_results = false;

    void check_idle() const
    {
        if (running)
        {
            throw std::runtime_error("this L-BFGS state is already running");
        }
    }
};

LbfgsState create_lbfgs(ae_int_t memory, Array values, OptimizerLength length)
{
    auto initial = ruby_array_to_real_1d_array(values);
    LbfgsState state;
    alglib::minlbfgscreate(length.value_or(initial.length()), memory, initial, state.native);
    return state;
}

LbfgsState create_lbfgs_finite_differences(ae_int_t memory, Array values, double step, OptimizerLength length)
{
    auto initial = ruby_array_to_real_1d_array(values);
    LbfgsState state;
    alglib::minlbfgscreatef(length.value_or(initial.length()), memory, initial, step, state.native);
    state.finite_differences = true;
    return state;
}

void set_lbfgs_conditions(LbfgsState &state, double epsg, double epsf, double epsx, ae_int_t maxits)
{
    state.check_idle();
    alglib::minlbfgssetcond(state.native, epsg, epsf, epsx, maxits);
}

void set_lbfgs_reporting(LbfgsState &state, bool enabled)
{
    state.check_idle();
    alglib::minlbfgssetxrep(state.native, enabled);
}

struct LbfgsCallbacks
{
    Object objective;
    Object progress;
    std::exception_ptr exception;

    template <typename Callback>
    void invoke(Callback callback)
    {
        try
        {
            callback();
        }
        catch (...)
        {
            // ALGLIB unwinds its optimizer but replaces the exception at its boundary.
            exception = std::current_exception();
            throw;
        }
    }
};

void evaluate_objective(const alglib::real_1d_array &x, double &value, void *context)
{
    auto &callbacks = *static_cast<LbfgsCallbacks *>(context);
    callbacks.invoke([&] {
        const Object result = callbacks.objective.call("call", real_1d_array_to_ruby_array(x));
        value = Rice::detail::From_Ruby<double>().convert(result.value());
    });
}

void evaluate_gradient(const alglib::real_1d_array &x, double &value, alglib::real_1d_array &gradient, void *context)
{
    auto &callbacks = *static_cast<LbfgsCallbacks *>(context);
    callbacks.invoke([&] {
        const Object output = callbacks.objective.call("call", real_1d_array_to_ruby_array(x));
        if (output.rb_type() != RUBY_T_ARRAY)
        {
            throw std::invalid_argument("the objective must return [value, gradient]");
        }
        const Array result(output);
        if (result.size() != 2 || result[1].rb_type() != RUBY_T_ARRAY)
        {
            throw std::invalid_argument("the objective must return [value, gradient]");
        }
        auto entries = ruby_array_to_real_1d_array(Array(result[1]));
        if (entries.length() != x.length())
        {
            throw std::invalid_argument("the gradient length must equal the number of variables");
        }
        value = Rice::detail::From_Ruby<double>().convert(result[0].value());
        for (ae_int_t index = 0; index < x.length(); ++index)
        {
            gradient[index] = entries[index];
        }
    });
}

void report_lbfgs_progress(const alglib::real_1d_array &x, double value, void *context)
{
    auto &callbacks = *static_cast<LbfgsCallbacks *>(context);
    callbacks.invoke([&] {
        callbacks.progress.call("call", real_1d_array_to_ruby_array(x), value);
    });
}

void optimize_lbfgs(LbfgsState &state, Object objective, Object progress)
{
    state.check_idle();
    if (state.needs_restart)
    {
        throw std::runtime_error("restart the L-BFGS state after a failed optimization");
    }
    if (!objective.respond_to("call") || (!progress.is_nil() && !progress.respond_to("call")))
    {
        throw std::invalid_argument("objective and optional progress must respond to call");
    }

    LbfgsCallbacks callbacks{objective, progress, {}};
    auto report = progress.is_nil() ? nullptr : &report_lbfgs_progress;
    state.running = true;
    state.has_results = false;
    try
    {
        if (state.finite_differences)
        {
            alglib::minlbfgsoptimize(state.native, &evaluate_objective, report, &callbacks);
        }
        else
        {
            alglib::minlbfgsoptimize(state.native, &evaluate_gradient, report, &callbacks);
        }
    }
    catch (...)
    {
        if (!callbacks.exception)
        {
            callbacks.exception = std::current_exception();
        }
    }
    state.running = false;
    if (callbacks.exception)
    {
        state.needs_restart = true;
        std::rethrow_exception(callbacks.exception);
    }
    state.has_results = true;
}

Array lbfgs_results(const LbfgsState &state)
{
    state.check_idle();
    if (!state.has_results)
    {
        throw std::runtime_error("L-BFGS results require a completed optimization");
    }
    alglib::real_1d_array solution;
    alglib::minlbfgsreport report;
    alglib::minlbfgsresults(state.native, solution, report);

    Hash metrics;
    metrics[Symbol("iterationscount")] = report.iterationscount;
    metrics[Symbol("nfev")] = report.nfev;
    metrics[Symbol("terminationtype")] = report.terminationtype;
    Array result(2L);
    result.push(real_1d_array_to_ruby_array(solution));
    result.push(metrics);
    return result;
}

void restart_lbfgs(LbfgsState &state, Array values)
{
    state.check_idle();
    auto initial = ruby_array_to_real_1d_array(values);
    alglib::minlbfgsrestartfrom(state.native, initial);
    state.needs_restart = false;
    state.has_results = false;
}

void terminate_lbfgs(LbfgsState &state)
{
    alglib::minlbfgsrequesttermination(state.native);
}
}

void init_alglib_optimization(Module raw)
{
    define_class_under<LbfgsState>(raw, "MinLBFGSState");
    raw.define_module_function("minlbfgscreate", &create_lbfgs, Arg("memory"), Arg("initial"),
                               Arg("n") = OptimizerLength{})
       .define_module_function("minlbfgscreatef", &create_lbfgs_finite_differences, Arg("memory"),
                               Arg("initial"), Arg("diff_step"), Arg("n") = OptimizerLength{})
       .define_module_function("minlbfgssetcond", &set_lbfgs_conditions)
       .define_module_function("minlbfgssetxrep", &set_lbfgs_reporting)
       .define_module_function("minlbfgsoptimize", &optimize_lbfgs, Arg("state"), Arg("objective"),
                               Arg("progress") = Object(Qnil))
       .define_module_function("minlbfgsresults", &lbfgs_results)
       .define_module_function("minlbfgsrestartfrom", &restart_lbfgs)
       .define_module_function("minlbfgsrequesttermination", &terminate_lbfgs);
}
