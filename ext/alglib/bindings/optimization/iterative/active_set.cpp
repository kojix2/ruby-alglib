#include "bindings.hpp"
#include "optimization/iterative/scalar_optimizer.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace scalar_optimizer;
using alglib::minasareport;
using alglib::minasastate;
using ActiveSet = ReverseCommunication<Protocol<minasastate, alglib::minasaiteration, false>>;

ActiveSet create_bound(Array initial, Array lower, Array upper, Length dimensions)
{
    const auto n = dimensions.value_or(initial.size());
    ActiveSet::NativeState state{minasastate{}, n};
    alglib::minasacreate(n, real_vector(initial, n), real_vector(lower, n), real_vector(upper, n), state.state);
    return ActiveSet(state);
}

void restart_bound(ActiveSet &solver, Array initial, Array lower, Array upper)
{
    solver.restart([&](auto &state) {
        const auto n = state.variables;
        alglib::minasarestartfrom(state.state, real_vector(initial, n), real_vector(lower, n), real_vector(upper, n));
    });
}
}

void bind_active_set(Module raw)
{
    define_class_under<ActiveSet>(raw, "MinASAState");
    define_report<minasareport>(raw, "MinASAReport")
        .define_method("activeconstraints", [](const minasareport &report) { return report.activeconstraints; });
    const Arg state("state"), initial("initial"), lower("lower"), upper("upper");
    raw.define_module_function("minasacreate", &create_bound, initial, lower, upper, Arg("n") = Length{})
       .define_module_function("minasarestartfrom", &restart_bound, state, initial, lower, upper)
       .define_module_function("minasasetcond", &configure<ActiveSet, alglib::minasasetcond, double, double, double, ae_int_t>,
                               state, Arg("epsg"), Arg("epsf"), Arg("epsx"), Arg("max_iterations"))
       .define_module_function("minasasetxrep", &configure<ActiveSet, alglib::minasasetxrep, bool>, state, Arg("enabled"))
       .define_module_function("minasasetalgorithm", &configure<ActiveSet, alglib::minasasetalgorithm, ae_int_t>, state, Arg("algorithm"))
       .define_module_function("minasasetstpmax", &configure<ActiveSet, alglib::minasasetstpmax, double>, state, Arg("max_step"))
       .define_module_function("minasaiteration", &iterate<ActiveSet>, state, Arg("reply") = Object(Qnil))
       .define_module_function("minasaoptimize", &optimize<ActiveSet>, state, Arg("objective"), Arg("progress") = Object(Qnil))
       .define_module_function("minasaresults", &results_fresh<ActiveSet, minasareport, alglib::minasaresults>, state)
       .define_module_function("minasaresultsbuf", &results_buffer<ActiveSet, minasareport, alglib::minasaresultsbuf>,
                               state, Arg("output"));
}
}
