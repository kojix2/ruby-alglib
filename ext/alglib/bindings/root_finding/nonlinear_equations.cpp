#include "bindings.hpp"
#include "support/numerical_results.hpp"
#include "support/reverse_communication.hpp"
#include "solvers.h"
#include <cmath>
#include <optional>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::nleqreport;
using alglib::nleqstate;
using alglib::real_1d_array;
using Length = std::optional<ae_int_t>;

struct LMProtocol
{
    struct NativeState
    {
        nleqstate state;
        ae_int_t variables;
        ae_int_t equations;
        bool merit_overflow = false;
    };

    static bool advance(NativeState &solver)
    {
        return !solver.merit_overflow && alglib::nleqiteration(solver.state);
    }

    static Object request(const NativeState &solver)
    {
        const auto &state = solver.state;
        Array request;
        if (state.needf)
        {
            request.push(Symbol("merit"));
        }
        else if (state.needfij)
        {
            request.push(Symbol("jacobian"));
        }
        else if (state.xupdated)
        {
            request.push(Symbol("progress"));
        }
        else
        {
            throw std::runtime_error("unexpected nonlinear solver request");
        }
        request.push(to_ruby(state.x, solver.variables));
        if (state.xupdated)
        {
            request.push(state.f);
        }
        return request;
    }

    static void reply(NativeState &solver, Object response)
    {
        auto &state = solver.state;
        if (state.xupdated)
        {
            if (!response.is_nil())
            {
                throw std::invalid_argument("progress notifications do not accept a reply");
            }
            return;
        }
        if (state.needf)
        {
            if (response.rb_type() == RUBY_T_ARRAY)
            {
                const auto residuals = real_vector(Array(response));
                if (residuals.length() != solver.equations || !finite_vector(residuals))
                {
                    throw std::invalid_argument("merit residuals must be finite with one entry per equation");
                }
                double squared_norm = 0.0;
                for (ae_int_t i = 0; i < residuals.length(); ++i)
                {
                    squared_norm += residuals[i] * residuals[i];
                }
                solver.merit_overflow = !std::isfinite(squared_norm);
                state.f = squared_norm;
                return;
            }
            if (response.is_nil())
            {
                throw std::invalid_argument("a value is required for the merit function request");
            }
            const auto value = Rice::detail::From_Ruby<double>().convert(response.value());
            if (!std::isfinite(value) || value < 0.0)
            {
                throw std::invalid_argument("merit value must be finite and nonnegative");
            }
            state.f = value;
            return;
        }
        if (!RB_TYPE_P(response.value(), RUBY_T_ARRAY))
        {
            throw std::invalid_argument("the Jacobian reply must be [residuals, jacobian]");
        }
        const Array result(response);
        if (result.size() != 2 || !RB_TYPE_P(result[0].value(), RUBY_T_ARRAY) || !RB_TYPE_P(result[1].value(), RUBY_T_ARRAY))
        {
            throw std::invalid_argument("the Jacobian reply must be [residuals, jacobian]");
        }
        const auto residuals = real_vector(Array(result[0]));
        const auto jacobian = real_matrix(Array(result[1]));
        if (residuals.length() != solver.equations || jacobian.rows() != solver.equations ||
            jacobian.cols() != solver.variables)
        {
            throw std::invalid_argument("residual and Jacobian dimensions must match the nonlinear system");
        }
        for (ae_int_t row = 0; row < solver.equations; ++row)
        {
            if (!std::isfinite(residuals[row]))
            {
                throw std::invalid_argument("residuals must be finite");
            }
            for (ae_int_t column = 0; column < solver.variables; ++column)
            {
                if (!std::isfinite(jacobian[row][column]))
                {
                    throw std::invalid_argument("Jacobian entries must be finite");
                }
            }
        }
        for (ae_int_t row = 0; row < solver.equations; ++row)
        {
            state.fi[row] = residuals[row];
            for (ae_int_t column = 0; column < solver.variables; ++column)
            {
                state.j[row][column] = jacobian[row][column];
            }
        }
    }
};

using NonlinearSolver = ReverseCommunication<LMProtocol>;

NonlinearSolver create(ae_int_t equations, Array initial, Length variables)
{
    const auto n = variables.value_or(initial.size());
    LMProtocol::NativeState state{nleqstate{}, n, equations};
    alglib::nleqcreatelm(n, equations, real_vector(initial, n), state.state);
    return NonlinearSolver(state);
}

template <auto function, typename... Args>
void configure(NonlinearSolver &solver, Args... args)
{
    solver.configure([&](LMProtocol::NativeState &native) {
        function(native.state, args..., alglib::xdefault);
    });
}

Object iteration(NonlinearSolver &solver, Object reply)
{
    return solver.iterate(reply);
}

void solve(NonlinearSolver &solver, Object merit, Object jacobian, Object progress)
{
    if (!merit.respond_to("call") || !jacobian.respond_to("call") ||
        (!progress.is_nil() && !progress.respond_to("call")))
    {
        throw std::invalid_argument("merit, Jacobian, and optional progress callbacks must respond to call");
    }
    solver.drive([&](Object input) -> Object {
        const Array request(input);
        const Object point = request[1];
        if (request[0].value() == Symbol("merit").value())
        {
            return merit.call("call", point);
        }
        if (request[0].value() == Symbol("jacobian").value())
        {
            return jacobian.call("call", point);
        }
        if (!progress.is_nil())
        {
            progress.call("call", point, Object(request[2]));
        }
        return Object(Qnil);
    });
}

template <void (*function)(const nleqstate &, real_1d_array &, nleqreport &, alglib::xparams)>
Array result(NonlinearSolver &solver, std::optional<Array> output)
{
    const auto &state = solver.completed();
    real_1d_array values;
    nleqreport report;
    function(state.state, values, report, alglib::xdefault);
    if (state.merit_overflow)
    {
        report.terminationtype = nonfinite_termination;
        ++report.nfunc;
    }
    return numerical_result(report, finite_vector(values), [&] {
        return output ? write_vector_buffer(*output, values, state.variables) : to_ruby(values, state.variables);
    });
}

Array results(NonlinearSolver &solver)
{
    return result<alglib::nleqresults>(solver, std::nullopt);
}

Array results_buffer(NonlinearSolver &solver, Array output)
{
    return result<alglib::nleqresultsbuf>(solver, output);
}

void restart(NonlinearSolver &solver, Array initial)
{
    solver.restart([&](LMProtocol::NativeState &native) {
        alglib::nleqrestartfrom(native.state, real_vector(initial, native.variables));
        native.merit_overflow = false;
    });
}
}

void bind_nonlinear_equations(Module raw)
{
    define_class_under<NonlinearSolver>(raw, "NLEQState");
    define_class_under<nleqreport>(raw, "NLEQReport")
        .define_method("terminationtype", [](const nleqreport &report) { return report.terminationtype; })
        .define_method("iterationscount", [](const nleqreport &report) { return report.iterationscount; })
        .define_method("nfunc", [](const nleqreport &report) { return report.nfunc; })
        .define_method("njac", [](const nleqreport &report) { return report.njac; });

    const Arg state("state"), initial("initial");
    raw.define_module_function("nleqcreatelm", &create, Arg("equations"), initial, Arg("n") = Length{})
       .define_module_function("nleqsetcond", &configure<alglib::nleqsetcond, double, ae_int_t>,
                               state, Arg("eps"), Arg("max_iterations") = ae_int_t{0})
       .define_module_function("nleqsetxrep", &configure<alglib::nleqsetxrep, bool>, state, Arg("enabled"))
       .define_module_function("nleqsetstpmax", &configure<alglib::nleqsetstpmax, double>, state, Arg("max_step"))
       .define_module_function("nleqiteration", &iteration, state, Arg("reply") = Object(Qnil))
       .define_module_function("nleqsolve", &solve, state, Arg("merit"), Arg("jacobian"), Arg("progress") = Object(Qnil))
       .define_module_function("nleqresults", &results, state)
       .define_module_function("nleqresultsbuf", &results_buffer, state, Arg("output"))
       .define_module_function("nleqrestartfrom", &restart, state, initial);
}
}
