#include "bindings.hpp"
#include "dataanalysis.h"
#include "support/arrays.hpp"
#include "support/default_parameters.hpp"
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::mcpdreport;
using alglib::mcpdstate;
using alglib::real_2d_array;
using Length = std::optional<ae_int_t>;

constexpr auto element_limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));

template <auto constructor, typename... Arguments>
mcpdstate create(ae_int_t n, Arguments... args)
{
    if (n > 0 && n > (element_limit - 1) / n / n)
    {
        throw std::range_error("Markov chain dimension exceeds native storage");
    }
    mcpdstate state;
    constructor(n, args..., state, alglib::xdefault);
    return state;
}

void add_track(mcpdstate &state, Array data, Length n)
{
    const auto rows = n.value_or(data.size());
    if (rows == 0)
    {
        return;
    }
    const auto &native = *state.c_ptr();
    if (rows > element_limit / (4 * native.n) - native.npairs)
    {
        throw std::range_error("Markov observations exceed native storage");
    }
    alglib::mcpdaddtrack(state, real_matrix(data, rows, native.n), rows);
}

template <auto configure>
void set_matrix(mcpdstate &state, Array data)
{
    const auto n = state.c_ptr()->n;
    configure(state, real_matrix(data, n, n), alglib::xdefault);
}

void set_bounds(mcpdstate &state, Array lower, Array upper)
{
    const auto n = state.c_ptr()->n;
    alglib::mcpdsetbc(state, real_matrix(lower, n, n), real_matrix(upper, n, n));
}

void set_linear_constraints(mcpdstate &state, Array coefficients, Array types, Length n)
{
    const auto rows = n.value_or(coefficients.size());
    const auto states = state.c_ptr()->n;
    const auto width = states * states + 1;
    if (rows < 0)
    {
        throw std::invalid_argument("Markov constraint count cannot be negative");
    }
    if (rows > element_limit / width - states)
    {
        throw std::range_error("Markov constraints exceed native storage");
    }
    alglib::mcpdsetlc(state, real_matrix(coefficients, rows, width), integer_vector(types, rows), rows);
}

Array results(const mcpdstate &state)
{
    real_2d_array transitions;
    mcpdreport report;
    alglib::mcpdresults(state, transitions, report);
    Array result;
    result.push(to_ruby(transitions));
    result.push(std::move(report), true);
    return result;
}
}

void bind_markov_chain(Module raw)
{
    define_class_under<mcpdstate>(raw, "MCPDState");
    define_class_under<mcpdreport>(raw, "MCPDReport")
        .define_method("terminationtype", [](const mcpdreport &report) { return report.terminationtype; })
        .define_method("inneriterationscount", [](const mcpdreport &report) { return report.inneriterationscount; })
        .define_method("outeriterationscount", [](const mcpdreport &report) { return report.outeriterationscount; })
        .define_method("nfev", [](const mcpdreport &report) { return report.nfev; });

    const Arg state("state"), n("states"), entry("entry"), exit("exit"), row("row"), column("column");
    raw.define_module_function("mcpdcreate", &create<alglib::mcpdcreate>, n)
       .define_module_function("mcpdcreateentry", &create<alglib::mcpdcreateentry, ae_int_t>, n, entry)
       .define_module_function("mcpdcreateexit", &create<alglib::mcpdcreateexit, ae_int_t>, n, exit)
       .define_module_function("mcpdcreateentryexit", &create<alglib::mcpdcreateentryexit, ae_int_t, ae_int_t>, n, entry, exit)
       .define_module_function("mcpdaddtrack", &add_track, state, Arg("track"), Arg("n") = Length{})
       .define_module_function("mcpdsetec", &set_matrix<alglib::mcpdsetec>, state, Arg("equalities"))
       .define_module_function("mcpdaddec", with_default_parameters<alglib::mcpdaddec>(), state, row, column, Arg("value"))
       .define_module_function("mcpdsetbc", &set_bounds, state, Arg("lower"), Arg("upper"))
       .define_module_function("mcpdaddbc", with_default_parameters<alglib::mcpdaddbc>(),
                               state, row, column, Arg("lower"), Arg("upper"))
       .define_module_function("mcpdsetlc", &set_linear_constraints, state,
                               Arg("coefficients"), Arg("types"), Arg("n") = Length{})
       .define_module_function("mcpdsettikhonovregularizer", with_default_parameters<alglib::mcpdsettikhonovregularizer>(),
                               state, Arg("penalty"))
       .define_module_function("mcpdsetprior", &set_matrix<alglib::mcpdsetprior>, state, Arg("prior"))
       .define_module_function("mcpdsetpredictionweights", [](mcpdstate &solver, Array weights) {
           alglib::mcpdsetpredictionweights(solver, real_vector(weights, solver.c_ptr()->n));
       }, state, Arg("weights"))
       .define_module_function("mcpdsolve", with_default_parameters<alglib::mcpdsolve>(), state)
       .define_module_function("mcpdresults", &results, state);
}
}
