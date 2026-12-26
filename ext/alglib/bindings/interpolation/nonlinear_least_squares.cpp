#include "bindings.hpp"
#include "support/numerical_results.hpp"
#include "interpolation.h"
#include "interpolation/inputs.hpp"
#include "support/reverse_communication.hpp"
#include <cmath>
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::lsfitreport;
using alglib::lsfitstate;
using alglib::real_1d_array;
using interpolation_inputs::Length;

double finite_value(Object value)
{
    if (value.is_nil())
    {
        throw std::invalid_argument("a model value is required for the pending request");
    }
    const auto result = Rice::detail::From_Ruby<double>().convert(value.value());
    if (!std::isfinite(result))
    {
        throw std::invalid_argument("model value must be finite");
    }
    return result;
}

struct FittingProtocol
{
    using NativeState = lsfitstate;

    static bool advance(NativeState &state)
    {
        return alglib::lsfititeration(state);
    }

    static Object request(const NativeState &state)
    {
        const auto &native = *state.c_ptr();
        Array query;
        if (native.xupdated)
        {
            query.push(Symbol("progress"));
            query.push(to_ruby(native.c, native.k));
            query.push(native.f);
            return query;
        }
        if (!native.needf && !native.needfg)
        {
            throw std::runtime_error("unexpected least-squares fitting request");
        }
        query.push(Symbol(native.needfg ? "gradient" : "value"));
        query.push(to_ruby(native.c, native.k));
        query.push(to_ruby(native.x, native.m));
        return query;
    }

    static void reply(NativeState &state, Object response)
    {
        auto &native = *state.c_ptr();
        if (native.xupdated)
        {
            if (!response.is_nil())
            {
                throw std::invalid_argument("progress notifications do not accept a reply");
            }
            return;
        }
        if (native.needf)
        {
            native.f = finite_value(response);
            return;
        }
        if (!RB_TYPE_P(response.value(), RUBY_T_ARRAY))
        {
            throw std::invalid_argument("the gradient reply must be [value, gradient]");
        }
        const Array result(response);
        if (result.size() != 2 || !RB_TYPE_P(result[1].value(), RUBY_T_ARRAY))
        {
            throw std::invalid_argument("the gradient reply must be [value, gradient]");
        }
        const Array gradient(result[1]);
        if (gradient.size() != native.k)
        {
            throw std::invalid_argument("the gradient must have one entry per fitted parameter");
        }
        const auto value = finite_value(Object(result[0]));
        const auto derivatives = real_vector(gradient);
        for (ae_int_t index = 0; index < native.k; ++index)
        {
            if (!std::isfinite(derivatives[index]))
            {
                throw std::invalid_argument("gradient entries must be finite");
            }
        }
        native.f = value;
        for (ae_int_t index = 0; index < native.k; ++index)
        {
            native.g.ptr.p_double[index] = derivatives[index];
        }
    }
};

using Fitter = ReverseCommunication<FittingProtocol>;

struct Dataset
{
    alglib::real_2d_array arguments;
    real_1d_array values;
    real_1d_array parameters;
};

Dataset read_dataset(Array x, Array y, Array initial, Length n, Length m, Length k)
{
    if (!n && x.size() != y.size())
    {
        throw std::invalid_argument("one observed value is required for each argument row");
    }
    return {real_matrix(x, n, m), real_vector(y, n.value_or(y.size())), real_vector(initial, k.value_or(initial.size()))};
}

real_1d_array read_weights(Array weights, const Dataset &data, Length n)
{
    if (!n && weights.size() != data.values.length())
    {
        throw std::invalid_argument("one weight is required for each observed value");
    }
    return real_vector(weights, data.values.length());
}

Fitter create_f(Array x, Array y, Array initial, double step, Length n, Length m, Length k)
{
    const auto [arguments, values, parameters] = read_dataset(x, y, initial, n, m, k);
    lsfitstate state;
    alglib::lsfitcreatef(arguments, values, parameters, arguments.rows(), arguments.cols(), parameters.length(), step, state);
    return Fitter(state);
}

Fitter create_wf(Array x, Array y, Array weights, Array initial, double step, Length n, Length m, Length k)
{
    const auto data = read_dataset(x, y, initial, n, m, k);
    const auto importance = read_weights(weights, data, n);
    const auto &[arguments, values, parameters] = data;
    lsfitstate state;
    alglib::lsfitcreatewf(arguments, values, importance, parameters,
                          arguments.rows(), arguments.cols(), parameters.length(), step, state);
    return Fitter(state);
}

Fitter create_fg(Array x, Array y, Array initial, Length n, Length m, Length k)
{
    const auto [arguments, values, parameters] = read_dataset(x, y, initial, n, m, k);
    lsfitstate state;
    alglib::lsfitcreatefg(arguments, values, parameters, arguments.rows(), arguments.cols(), parameters.length(), state);
    return Fitter(state);
}

Fitter create_wfg(Array x, Array y, Array weights, Array initial, Length n, Length m, Length k)
{
    const auto data = read_dataset(x, y, initial, n, m, k);
    const auto importance = read_weights(weights, data, n);
    const auto &[arguments, values, parameters] = data;
    lsfitstate state;
    alglib::lsfitcreatewfg(arguments, values, importance, parameters,
                           arguments.rows(), arguments.cols(), parameters.length(), state);
    return Fitter(state);
}

template <auto function, typename... Args>
void configure(Fitter &fitter, Args... args)
{
    fitter.configure([&](lsfitstate &state) { function(state, args..., alglib::xdefault); });
}

void set_scale(Fitter &fitter, Array values)
{
    fitter.configure([&](lsfitstate &state) {
        const auto k = state.c_ptr()->k;
        const auto scale = real_vector(values, k);
        for (ae_int_t i = 0; i < k; ++i)
        {
            if (!std::isfinite(scale[i]) || scale[i] == 0.0)
            {
                throw std::invalid_argument("parameter scales must be finite and nonzero");
            }
        }
        alglib::lsfitsetscale(state, scale);
    });
}

void set_bounds(Fitter &fitter, Array lower, Array upper)
{
    fitter.configure([&](lsfitstate &state) {
        const auto k = state.c_ptr()->k;
        const auto lo = real_vector(lower, k);
        const auto hi = real_vector(upper, k);
        constexpr auto infinity = std::numeric_limits<double>::infinity();
        for (ae_int_t i = 0; i < k; ++i)
        {
            if (!(lo[i] <= hi[i]) || lo[i] == infinity || hi[i] == -infinity)
            {
                throw std::invalid_argument("lower and upper bounds must define a valid interval");
            }
        }
        alglib::lsfitsetbc(state, lo, hi);
    });
}

void set_constraints(Fitter &fitter, Array coefficients, Array types, Length count)
{
    if (!count && coefficients.size() != types.size())
    {
        throw std::invalid_argument("one constraint type is required for each coefficient row");
    }
    fitter.configure([&](lsfitstate &state) {
        const auto n = count.value_or(coefficients.size());
        alglib::lsfitsetlc(state, real_matrix(coefficients, n, state.c_ptr()->k + 1), integer_vector(types, n), n);
    });
}

Object iterate(Fitter &fitter, Object response)
{
    return fitter.iterate(response);
}

void fit(Fitter &fitter, Object model, Object gradient, Object progress)
{
    if (!model.respond_to("call") || (!gradient.is_nil() && !gradient.respond_to("call")) ||
        (!progress.is_nil() && !progress.respond_to("call")))
    {
        throw std::invalid_argument("model and optional gradient and progress callbacks must respond to call");
    }
    fitter.drive([&](Object input) -> Object {
        const Array query(input);
        const Object parameters(query[1]), value(query[2]);
        if (query[0].value() == Symbol("value").value())
        {
            return model.call("call", parameters, value);
        }
        if (query[0].value() == Symbol("gradient").value())
        {
            if (gradient.is_nil())
            {
                throw std::invalid_argument("an analytic gradient callback is required for this fitter");
            }
            return gradient.call("call", parameters, value);
        }
        if (!progress.is_nil())
        {
            progress.call("call", parameters, value);
        }
        return Object(Qnil);
    });
}

Array results(const Fitter &fitter)
{
    real_1d_array coefficients;
    lsfitreport report;
    alglib::lsfitresults(fitter.completed(), coefficients, report);
    return numerical_result(report, finite_vector(coefficients) && std::isfinite(report.rmserror),
                            [&] { return to_ruby(coefficients); });
}
}

void bind_nonlinear_least_squares(Module raw)
{
    define_class_under<Fitter>(raw, "LSFitState");

    const Arg x("x"), y("y"), initial("initial"), weights("weights"), step("diff_step"), state("state");
    raw.define_module_function("lsfitcreatef", &create_f, x, y, initial, step,
                               Arg("n") = Length{}, Arg("m") = Length{}, Arg("k") = Length{})
       .define_module_function("lsfitcreatewf", &create_wf, x, y, weights, initial, step,
                               Arg("n") = Length{}, Arg("m") = Length{}, Arg("k") = Length{})
       .define_module_function("lsfitcreatefg", &create_fg, x, y, initial,
                               Arg("n") = Length{}, Arg("m") = Length{}, Arg("k") = Length{})
       .define_module_function("lsfitcreatewfg", &create_wfg, x, y, weights, initial,
                               Arg("n") = Length{}, Arg("m") = Length{}, Arg("k") = Length{})
       .define_module_function("lsfitsetnonmonotonicsteps", &configure<alglib::lsfitsetnonmonotonicsteps, ae_int_t>, state, Arg("count"))
       .define_module_function("lsfitsetnumdiff", &configure<alglib::lsfitsetnumdiff, ae_int_t>, state, Arg("formula"))
       .define_module_function("lsfitsetcond", &configure<alglib::lsfitsetcond, double, ae_int_t>,
                               state, Arg("epsx"), Arg("max_iterations") = ae_int_t{0})
       .define_module_function("lsfitsetstpmax", &configure<alglib::lsfitsetstpmax, double>, state, Arg("max_step"))
       .define_module_function("lsfitsetxrep", &configure<alglib::lsfitsetxrep, bool>, state, Arg("enabled"))
       .define_module_function("lsfitsetscale", &set_scale, state, Arg("scale"))
       .define_module_function("lsfitsetbc", &set_bounds, state, Arg("lower"), Arg("upper"))
       .define_module_function("lsfitsetlc", &set_constraints, state, Arg("constraints"), Arg("types"), Arg("k") = Length{})
       .define_module_function("lsfitsetgradientcheck", &configure<alglib::lsfitsetgradientcheck, double>, state, Arg("step"))
       .define_module_function("lsfititeration", &iterate, state, Arg("reply") = Object(Qnil))
       .define_module_function("lsfitfit", &fit, state, Arg("model"), Arg("gradient") = Object(Qnil), Arg("progress") = Object(Qnil))
       .define_module_function("lsfitresults", &results, state);
}
}
