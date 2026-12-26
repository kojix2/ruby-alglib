#include "alglib_converters.h"
#include "integration.h"
#include "ruby_alglib_reverse_communication.h"
#include <utility>

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;

template <auto function, bool kronrod, typename... Args>
Array quadrature(Args... args)
{
    ae_int_t info = 0;
    real_1d_array nodes;
    real_1d_array weights;
    real_1d_array gauss_weights;
    if constexpr (kronrod)
    {
        function(args..., info, nodes, weights, gauss_weights, alglib::xdefault);
    }
    else
    {
        function(args..., info, nodes, weights, alglib::xdefault);
    }
    Array result;
    result.push(info);
    result.push(real_1d_array_to_ruby_array(nodes));
    result.push(real_1d_array_to_ruby_array(weights));
    if constexpr (kronrod)
    {
        result.push(real_1d_array_to_ruby_array(gauss_weights));
    }
    return result;
}

Array gauss_recurrence(Array alpha, Array beta, double mu0, ae_int_t n)
{
    const ae_int_t length = n > 0 ? n : 0;
    auto a = ruby_array_prefix_to_real_1d_array(alpha, length);
    auto b = ruby_array_prefix_to_real_1d_array(beta, length);
    return quadrature<alglib::gqgeneraterec, false>(a, b, mu0, n);
}

Array gauss_lobatto(Array alpha, Array beta, double mu0, double left, double right, ae_int_t n)
{
    const ae_int_t length = n >= 3 ? n - 1 : 0;
    auto a = ruby_array_prefix_to_real_1d_array(alpha, length);
    auto b = ruby_array_prefix_to_real_1d_array(beta, length);
    return quadrature<alglib::gqgenerategausslobattorec, false>(a, b, mu0, left, right, n);
}

Array gauss_radau(Array alpha, Array beta, double mu0, double left, ae_int_t n)
{
    const ae_int_t length = n >= 2 ? n : 0;
    auto a = ruby_array_prefix_to_real_1d_array(alpha, length > 0 ? length - 1 : 0);
    auto b = ruby_array_prefix_to_real_1d_array(beta, length);
    return quadrature<alglib::gqgenerategaussradaurec, false>(a, b, mu0, left, n);
}

Array kronrod_recurrence(Array alpha, Array beta, double mu0, ae_int_t n)
{
    const bool valid_order = n >= 3 && n % 2 != 0;
    const ae_int_t k = n / 2;
    auto a = ruby_array_prefix_to_real_1d_array(alpha, valid_order ? k + k / 2 + 1 : 0);
    auto b = ruby_array_prefix_to_real_1d_array(beta, valid_order ? k + (k + 1) / 2 + 1 : 0);
    // The reference leaves beta[0] unused. ALGLIB checks it before replacing it with mu0.
    if (valid_order)
    {
        b[0] = mu0;
    }
    return quadrature<alglib::gkqgeneraterec, true>(a, b, mu0, n);
}

Array kronrod_legendre_table(ae_int_t n)
{
    real_1d_array nodes;
    real_1d_array kronrod_weights;
    real_1d_array gauss_weights;
    double epsilon = 0.0;
    alglib::gkqlegendretbl(n, nodes, kronrod_weights, gauss_weights, epsilon);
    Array result;
    result.push(real_1d_array_to_ruby_array(nodes));
    result.push(real_1d_array_to_ruby_array(kronrod_weights));
    result.push(real_1d_array_to_ruby_array(gauss_weights));
    result.push(epsilon);
    return result;
}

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
        state.f = Rice::detail::From_Ruby<double>().convert(value.value());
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
    Array result;
    result.push(value);
    result.push(std::move(report), true);
    return result;
}
}

void init_alglib_integration(Module raw)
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
       .define_module_function("autogkresults", &integration_results)
       .define_module_function("gqgeneraterec", &gauss_recurrence)
       .define_module_function("gqgenerategausslobattorec", &gauss_lobatto)
       .define_module_function("gqgenerategaussradaurec", &gauss_radau)
       .define_module_function("gqgenerategausslegendre", &quadrature<alglib::gqgenerategausslegendre, false, ae_int_t>)
       .define_module_function("gqgenerategaussjacobi",
                               &quadrature<alglib::gqgenerategaussjacobi, false, ae_int_t, double, double>)
       .define_module_function("gqgenerategausslaguerre",
                               &quadrature<alglib::gqgenerategausslaguerre, false, ae_int_t, double>)
       .define_module_function("gqgenerategausshermite", &quadrature<alglib::gqgenerategausshermite, false, ae_int_t>)
       .define_module_function("gkqgeneraterec", &kronrod_recurrence)
       .define_module_function("gkqgenerategausslegendre", &quadrature<alglib::gkqgenerategausslegendre, true, ae_int_t>)
       .define_module_function("gkqgenerategaussjacobi",
                               &quadrature<alglib::gkqgenerategaussjacobi, true, ae_int_t, double, double>)
       .define_module_function("gkqlegendrecalc", &quadrature<alglib::gkqlegendrecalc, true, ae_int_t>)
       .define_module_function("gkqlegendretbl", &kronrod_legendre_table);
}
