#include "bindings.hpp"
#include "support/arrays.hpp"
#include "support/reverse_communication.hpp"
#include "statistics.h"
#include <cmath>
#include <limits>
#include <optional>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::mcmcreport;
using alglib::mcmcstate;
using alglib::real_2d_array;
using Length = std::optional<ae_int_t>;
constexpr ae_int_t evaluate_request = 4;
constexpr ae_int_t progress_request = -1;

void check_work_size(const alglib_impl::mcmcstate &state)
{
    constexpr auto limit = std::numeric_limits<ae_int_t>::max();
    // Include room for aligned rows and the row pointer in ALGLIB's matrix storage.
    constexpr auto padding = 64;
    constexpr auto element_bytes = static_cast<ae_int_t>(sizeof(double));
    if (state.n > (limit - padding) / element_bytes - 1)
    {
        throw std::range_error("sampler dimension exceeds the native storage range");
    }
    const auto row_bytes = (state.n + 1) * element_bytes + padding;
    const auto row_limit = (limit - padding) / row_bytes / state.popwidth;
    const auto burnin = state.initialstart ? state.burninlen : 0;
    if (state.popheight > row_limit || state.epochscnt > row_limit ||
        state.epochscnt > (limit - burnin) / state.thinby)
    {
        throw std::range_error("sampler work size exceeds the native storage range");
    }
}

Array vector_reply(const alglib_impl::ae_vector &vector, ae_int_t count)
{
    Array result(static_cast<long>(count));
    for (ae_int_t index = 0; index < count; ++index)
    {
        result.push(vector.ptr.p_double[index]);
    }
    return result;
}

struct MCMCProtocol
{
    using NativeState = mcmcstate;

    static bool advance(NativeState &state)
    {
        const auto &native = *state.c_ptr();
        if (native.rcommv2.stage == -1)
        {
            check_work_size(native);
        }
        return alglib::mcmciteration(state);
    }

    static bool at_progress(const NativeState &state)
    {
        return state.c_ptr()->rcommv2.requesttype == progress_request;
    }

    static Object request(const NativeState &state)
    {
        const auto &native = state.c_ptr()->rcommv2;
        Array request;
        switch (native.requesttype)
        {
        case evaluate_request:
            request.push(Symbol("log_likelihood"));
            request.push(vector_reply(native.querydata, native.queryvars));
            break;
        case progress_request:
            request.push(Symbol("progress"));
            request.push(vector_reply(native.reportx, 1));
            request.push(native.reportf);
            break;
        default:
            throw std::runtime_error("unexpected sampler request");
        }
        return request;
    }

    static void reply(NativeState &state, Object response)
    {
        if (at_progress(state))
        {
            if (!response.is_nil())
            {
                throw std::invalid_argument("progress notifications do not accept a reply");
            }
            return;
        }
        if (response.is_nil())
        {
            throw std::invalid_argument("a log likelihood is required for the pending request");
        }
        const auto value = Rice::detail::From_Ruby<double>().convert(response.value());
        if (std::isnan(value) || value == std::numeric_limits<double>::infinity())
        {
            throw std::invalid_argument("log likelihood must be finite or negative infinity");
        }
        state.c_ptr()->rcommv2.replyfi.ptr.p_double[0] = value;
    }
};

using Sampler = ReverseCommunication<MCMCProtocol>;

Sampler create(Array initial, double standard_deviation, Length variables)
{
    const auto n = variables.value_or(initial.size());
    mcmcstate state;
    alglib::mcmccreate1(n, real_vector(initial, n), standard_deviation, state);
    return Sampler(state);
}

Sampler create_from_population(Array population, Length variables, Length population_size)
{
    if (!variables && population_size && *population_size > 0 && population.size() != 0)
    {
        const Object first(population[0]);
        if (first.rb_type() != RUBY_T_ARRAY)
        {
            throw std::invalid_argument("Row 0 is not an Array");
        }
        variables = Array(first).size();
    }
    const auto points = variables
        ? real_matrix(population, population_size.value_or(population.size()), *variables)
        : real_matrix(population);
    mcmcstate state;
    alglib::mcmccreatefrompopulation(variables.value_or(points.cols()), points,
                                    population_size.value_or(points.rows()), state);
    return Sampler(state);
}

template <auto function, typename... Args>
void configure(Sampler &sampler, Args... args)
{
    sampler.configure([&](mcmcstate &state) { function(state, args..., alglib::xdefault); });
}

void set_scale(Sampler &sampler, Array scale)
{
    sampler.configure([&](mcmcstate &state) {
        alglib::mcmcsetscale(state, real_vector(scale, state.c_ptr()->n));
    });
}

void set_fixed_ladder(Sampler &sampler, Array temperatures, Length levels)
{
    const auto n = levels.value_or(temperatures.size());
    configure<alglib::mcmcsetfixedtemperatureladder>(sampler, real_vector(temperatures, n), n);
}

void set_adaptive_ladder(Sampler &sampler, double maximum, ae_int_t levels)
{
    if (levels > std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double)))
    {
        throw std::range_error("temperature ladder exceeds the native storage range");
    }
    configure<alglib::mcmcsetsartemperatureladder>(sampler, maximum, levels);
}

void set_differential_evolution(Sampler &sampler, ae_int_t walkers, ae_int_t epochs, double sigma, double gamma)
{
    sampler.configure([&](mcmcstate &state) { alglib::mcmcsetalgode(state, walkers, epochs, sigma, gamma); });
}

void set_snooker(Sampler &sampler, ae_int_t walkers, ae_int_t epochs, double gamma)
{
    sampler.configure([&](mcmcstate &state) { alglib::mcmcsetalgodesnooker(state, walkers, epochs, gamma); });
}

void set_gaussian(Sampler &sampler, ae_int_t walkers, ae_int_t epochs, Array covariance, bool upper)
{
    sampler.configure([&](mcmcstate &state) {
        const auto n = state.c_ptr()->n;
        alglib::mcmcsetalgogaussian(state, walkers, epochs, real_matrix(covariance, n, n), upper);
    });
}

Object iterate(Sampler &sampler, Object response)
{
    return sampler.iterate(response);
}

void run(Sampler &sampler, Object log_likelihood, Object progress)
{
    if (!log_likelihood.respond_to("call") || (!progress.is_nil() && !progress.respond_to("call")))
    {
        throw std::invalid_argument("log likelihood and optional progress callbacks must respond to call");
    }
    sampler.drive([&](Object input) -> Object {
        const Array request(input);
        if (request[0].value() == Symbol("log_likelihood").value())
        {
            return log_likelihood.call("call", Object(request[1]));
        }
        if (!progress.is_nil())
        {
            progress.call("call", Object(request[1]), Object(request[2]));
        }
        return Object(Qnil);
    });
}

template <auto function>
Array extract_results(const Sampler &sampler, std::optional<Array> buffer)
{
    const auto &state = sampler.snapshot(MCMCProtocol::at_progress);
    real_2d_array sample;
    ae_int_t count = 0;
    mcmcreport report;
    function(state, sample, count, report, alglib::xdefault);
    Array points = to_ruby(sample);
    if (buffer)
    {
        Rice::detail::protect(rb_ary_replace, buffer->value(), points.value());
        points = *buffer;
    }
    Array results;
    results.push(points);
    results.push(count);
    results.push(std::move(report), true);
    return results;
}

Array results(const Sampler &sampler)
{
    return extract_results<alglib::mcmcresults>(sampler, std::nullopt);
}

Array results_buffer(const Sampler &sampler, Array buffer)
{
    return extract_results<alglib::mcmcresultsbuf>(sampler, buffer);
}

void terminate(Sampler &sampler)
{
    sampler.notify([](mcmcstate &state) { alglib::mcmcrequesttermination(state); });
}

bool restart(Sampler &sampler, ae_int_t epochs)
{
    return sampler.restart_if([&](mcmcstate &state) { return alglib::mcmcrestart(state, epochs); });
}
}

void bind_mcmc(Module raw)
{
    define_class_under<Sampler>(raw, "MCMCState");
    define_class_under<mcmcreport>(raw, "MCMCReport")
        .define_method("nfev", [](const mcmcreport &report) { return report.nfev; })
        .define_method("acceptrate", [](const mcmcreport &report) { return report.acceptrate; })
        .define_method("swapacceptrate", [](const mcmcreport &report) { return report.swapacceptrate; })
        .define_method("autocorrtimes", [](const mcmcreport &report) { return to_ruby(report.autocorrtimes); });

    const Arg state("state"), walkers("walkers"), epochs("epochs");
    raw.define_module_function("mcmccreate1", &create, Arg("initial"), Arg("standard_deviation"), Arg("n") = Length{})
       .define_module_function("mcmccreatefrompopulation", &create_from_population,
                               Arg("population"), Arg("n") = Length{}, Arg("population_size") = Length{})
       .define_module_function("mcmcsetscale", &set_scale, state, Arg("scale"))
       .define_module_function("mcmcsetladderadaptationrate", &configure<alglib::mcmcsetladderadaptationrate, double, double>,
                               state, Arg("nu0"), Arg("tau"))
       .define_module_function("mcmcsetfixedtemperatureladder", &set_fixed_ladder,
                               state, Arg("temperatures"), Arg("levels") = Length{})
       .define_module_function("mcmcsetsartemperatureladder", &set_adaptive_ladder, state, Arg("maximum"), Arg("levels"))
       .define_module_function("mcmcsetalgogoodmanweare", &configure<alglib::mcmcsetalgogoodmanweare, ae_int_t, ae_int_t>,
                               state, walkers, epochs)
       .define_module_function("mcmcsetalgostretch", &configure<alglib::mcmcsetalgostretch, ae_int_t, ae_int_t>, state, walkers, epochs)
       .define_module_function("mcmcsetalgowalk", &configure<alglib::mcmcsetalgowalk, ae_int_t, ae_int_t, ae_int_t>,
                               state, walkers, epochs, Arg("helpers"))
       .define_module_function("mcmcsetalgode", &set_differential_evolution,
                               state, walkers, epochs, Arg("sigma") = 0.0, Arg("gamma") = 0.0)
       .define_module_function("mcmcsetalgodesnooker", &set_snooker, state, walkers, epochs, Arg("gamma") = 0.0)
       .define_module_function("mcmcsetalgogaussian", &set_gaussian, state, walkers, epochs, Arg("covariance"), Arg("upper"))
       .define_module_function("mcmcsetburninlength", &configure<alglib::mcmcsetburninlength, ae_int_t>, state, Arg("length"))
       .define_module_function("mcmcsetthinningfactor", &configure<alglib::mcmcsetthinningfactor, ae_int_t>, state, Arg("factor"))
       .define_module_function("mcmcsetseed", &configure<alglib::mcmcsetseed, ae_int_t>, state, Arg("seed"))
       .define_module_function("mcmciteration", &iterate, state, Arg("reply") = Object(Qnil))
       .define_module_function("mcmcrun", &run, state, Arg("log_likelihood"), Arg("progress") = Object(Qnil))
       .define_module_function("mcmcresults", &results, state)
       .define_module_function("mcmcresultsbuf", &results_buffer, state, Arg("output"))
       .define_module_function("mcmcrequesttermination", &terminate, state)
       .define_module_function("mcmcsetxrep", &configure<alglib::mcmcsetxrep, bool>, state, Arg("enabled"))
       .define_module_function("mcmcrestart", &restart, state, Arg("epochs") = ae_int_t{0});
}
}
