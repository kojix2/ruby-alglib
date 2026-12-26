#include "bindings.hpp"
#include "optimization/iterative/scalar_optimizer.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace scalar_optimizer;
using alglib::minlbfgsreport;
using alglib::minlbfgsstate;
using Lbfgs = ReverseCommunication<Protocol<minlbfgsstate, alglib::minlbfgsiteration>>;
using Smoothness = void (*)(minlbfgsstate &, ae_int_t, alglib::xparams);

Lbfgs create_lbfgs(ae_int_t memory, Array values, Length length)
{
    const auto n = length.value_or(values.size());
    Lbfgs::NativeState state{minlbfgsstate{}, n};
    alglib::minlbfgscreate(n, memory, real_vector(values, n), state.state);
    return Lbfgs(state);
}

Lbfgs create_lbfgs_finite_differences(ae_int_t memory, Array values, double step, Length length)
{
    const auto n = length.value_or(values.size());
    Lbfgs::NativeState state{minlbfgsstate{}, n};
    alglib::minlbfgscreatef(n, memory, real_vector(values, n), step, state.state);
    return Lbfgs(state);
}

template <auto function>
void set_cholesky(Lbfgs &optimizer, Array matrix, bool upper)
{
    optimizer.configure([&](auto &native) {
        const auto n = native.variables;
        function(native.state, real_matrix(matrix, n, n), upper, alglib::xdefault);
    });
}

Array continuity_details(Lbfgs &optimizer)
{
    return optimizer.read_completed([](auto &native) {
        auto &monitor = native.state.c_ptr()->smonitor;
        alglib::optguardnonc0report short_step(&monitor.nonc0strrep);
        alglib::optguardnonc0report long_step(&monitor.nonc0lngrep);
        Array result;
        result.push(alglib::optguardnonc0report(short_step), true);
        result.push(alglib::optguardnonc0report(long_step), true);
        return result;
    });
}
}

void bind_lbfgs(Module raw)
{
    define_class_under<Lbfgs>(raw, "MinLBFGSState")
        .define_method("continuity_details", &continuity_details);
    define_report<minlbfgsreport>(raw, "MinLBFGSReport");
    const Arg state("state"), initial("initial"), memory("memory"), epsg("epsg"), epsf("epsf"), epsx("epsx");
    const Arg maxits("max_iterations"), output("output"), teststep("test_step");
    const auto n = Arg("n") = Length{};
    raw.define_module_function("minlbfgscreate", &create_lbfgs, memory, initial, n)
       .define_module_function("minlbfgscreatef", &create_lbfgs_finite_differences, memory, initial, Arg("diff_step"), n)
       .define_module_function("minlbfgssetcond", &configure<Lbfgs, alglib::minlbfgssetcond, double, double, double, ae_int_t>,
                               state, epsg, epsf, epsx, maxits)
       .define_module_function("minlbfgssetxrep", &configure<Lbfgs, alglib::minlbfgssetxrep, bool>, state, Arg("enabled"))
       .define_module_function("minlbfgssetstpmax", &configure<Lbfgs, alglib::minlbfgssetstpmax, double>, state, Arg("max_step"))
       .define_module_function("minlbfgssetscale", &configure_vector<Lbfgs, alglib::minlbfgssetscale>, state, Arg("scale"))
       .define_module_function("minlbfgssetprecdefault", &configure<Lbfgs, alglib::minlbfgssetprecdefault>, state)
       .define_module_function("minlbfgssetprecscale", &configure<Lbfgs, alglib::minlbfgssetprecscale>, state)
       .define_module_function("minlbfgssetprecdiag", &configure_vector<Lbfgs, alglib::minlbfgssetprecdiag>, state, Arg("diagonal"))
       .define_module_function("minlbfgssetpreccholesky", &set_cholesky<alglib::minlbfgssetpreccholesky>, state, Arg("factor"), Arg("upper"))
       .define_module_function("minlbfgssetcholeskypreconditioner", &set_cholesky<alglib::minlbfgssetcholeskypreconditioner>,
                               state, Arg("factor"), Arg("upper"))
       .define_module_function("minlbfgssetdefaultpreconditioner", &configure<Lbfgs, alglib::minlbfgssetdefaultpreconditioner>, state)
       .define_module_function("minlbfgsiteration", [](Lbfgs &solver, Object reply) { return solver.iterate(reply); },
                               state, Arg("reply") = Object(Qnil))
       .define_module_function("minlbfgsoptimize", &optimize<Lbfgs>, state, Arg("objective"), Arg("progress") = Object(Qnil))
       .define_module_function("minlbfgsresults", &results_fresh<Lbfgs, minlbfgsreport, alglib::minlbfgsresults>, state)
       .define_module_function("minlbfgsresultsbuf", &results_buffer<Lbfgs, minlbfgsreport, alglib::minlbfgsresultsbuf>, state, output)
       .define_module_function("minlbfgsrestartfrom", &restart<Lbfgs, alglib::minlbfgsrestartfrom>, state, initial)
       .define_module_function("minlbfgsrequesttermination", &terminate<Lbfgs, alglib::minlbfgsrequesttermination>, state)
       .define_module_function("minlbfgsoptguardgradient", &configure<Lbfgs, alglib::minlbfgsoptguardgradient, double>, state, teststep)
       .define_module_function("minlbfgsoptguardsmoothness",
                               &configure<Lbfgs, static_cast<Smoothness>(alglib::minlbfgsoptguardsmoothness), ae_int_t>,
                               state, Arg("level") = ae_int_t{1})
       .define_module_function("minlbfgsoptguardresults", &guard_report<Lbfgs, alglib::minlbfgsoptguardresults>, state)
       .define_module_function("minlbfgsoptguardnonc1test0results",
                               &guard_details<Lbfgs, alglib::optguardnonc1test0report, alglib::minlbfgsoptguardnonc1test0results>, state)
       .define_module_function("minlbfgsoptguardnonc1test1results",
                               &guard_details<Lbfgs, alglib::optguardnonc1test1report, alglib::minlbfgsoptguardnonc1test1results>, state);
}
}
