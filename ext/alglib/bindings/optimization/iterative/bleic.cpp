#include "bindings.hpp"
#include "optimization/linear_constraint_inputs.hpp"
#include "optimization/iterative/scalar_optimizer.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace scalar_optimizer;
using namespace linear_constraint_inputs;
using alglib::minbleicstate;
using alglib::minbleicreport;
using Bleic = ReverseCommunication<Protocol<minbleicstate, alglib::minbleiciteration>>;
using SignedLinear = void (*)(minbleicstate &, const alglib::real_2d_array &, const alglib::integer_1d_array &,
                              ae_int_t, alglib::xparams);
using Smoothness = void (*)(minbleicstate &, ae_int_t, alglib::xparams);
}

void bind_bleic(Module raw)
{
    define_class_under<Bleic>(raw, "MinBLEICState");
    define_report<minbleicreport>(raw, "MinBLEICReport")
        .define_method("varidx", [](const minbleicreport &report) { return report.varidx; })
        .define_method("debugfeasqpits", [](const minbleicreport &report) { return report.debugfeasqpits; })
        .define_method("debugfeasgpaits", [](const minbleicreport &report) { return report.debugfeasgpaits; })
        .define_method("debugeqerr", [](const minbleicreport &report) { return report.debugeqerr; })
        .define_method("debugfs", [](const minbleicreport &report) { return report.debugfs; })
        .define_method("debugff", [](const minbleicreport &report) { return report.debugff; })
        .define_method("debugdx", [](const minbleicreport &report) { return report.debugdx; })
        .define_method("inneriterationscount", [](const minbleicreport &report) { return report.inneriterationscount; })
        .define_method("outeriterationscount", [](const minbleicreport &report) { return report.outeriterationscount; });
    const Arg state("state"), initial("initial"), epsg("epsg"), epsf("epsf"), epsx("epsx");
    const auto n = Arg("n") = Length{};
    raw.define_module_function("minbleiccreate", &create<Bleic, minbleicstate, alglib::minbleiccreate>, initial, n)
       .define_module_function("minbleiccreatef", &create_finite_differences<Bleic, minbleicstate, alglib::minbleiccreatef>,
                               initial, Arg("diff_step"), n)
       .define_module_function("minbleicsetcond", &configure<Bleic, alglib::minbleicsetcond, double, double, double, ae_int_t>,
                               state, epsg, epsf, epsx, Arg("max_iterations"))
       .define_module_function("minbleicsetxrep", &configure<Bleic, alglib::minbleicsetxrep, bool>, state, Arg("enabled"))
       .define_module_function("minbleicsetstpmax", &configure<Bleic, alglib::minbleicsetstpmax, double>, state, Arg("max_step"))
       .define_module_function("minbleicsetscale", &configure_vector<Bleic, alglib::minbleicsetscale>, state, Arg("scale"))
       .define_module_function("minbleicsetprecdefault", &configure<Bleic, alglib::minbleicsetprecdefault>, state)
       .define_module_function("minbleicsetprecscale", &configure<Bleic, alglib::minbleicsetprecscale>, state)
       .define_module_function("minbleicsetprecdiag", &configure_vector<Bleic, alglib::minbleicsetprecdiag>, state, Arg("diagonal"))
       .define_module_function("minbleicsetbc", &configure_bounds<Bleic, alglib::minbleicsetbc>,
                               state, Arg("lower"), Arg("upper"))
       .define_module_function("minbleicsetlc", &set_linear_signed<Bleic, static_cast<SignedLinear>(alglib::minbleicsetlc)>,
                               state, Arg("coefficients"), Arg("types"), Arg("count") = Length{})
       .define_module_function("minbleicsetbarrierwidth", &configure<Bleic, alglib::minbleicsetbarrierwidth, double>, state, Arg("width"))
       .define_module_function("minbleicsetbarrierdecay", &configure<Bleic, alglib::minbleicsetbarrierdecay, double>, state, Arg("decay"))
       .define_module_function("minbleiciteration", &iterate<Bleic>, state, Arg("reply") = Object(Qnil))
       .define_module_function("minbleicoptimize", &optimize<Bleic>, state, Arg("objective"), Arg("progress") = Object(Qnil))
       .define_module_function("minbleicresults", &results_fresh<Bleic, minbleicreport, alglib::minbleicresults>, state)
       .define_module_function("minbleicresultsbuf", &results_buffer<Bleic, minbleicreport, alglib::minbleicresultsbuf>,
                               state, Arg("output"))
       .define_module_function("minbleicrestartfrom", &restart<Bleic, alglib::minbleicrestartfrom>, state, initial)
       .define_module_function("minbleicrequesttermination", &terminate<Bleic, alglib::minbleicrequesttermination>, state)
       .define_module_function("minbleicoptguardgradient", &configure<Bleic, alglib::minbleicoptguardgradient, double>,
                               state, Arg("test_step"))
       .define_module_function("minbleicoptguardsmoothness",
                               &configure<Bleic, static_cast<Smoothness>(alglib::minbleicoptguardsmoothness), ae_int_t>,
                               state, Arg("level") = ae_int_t{1})
       .define_module_function("minbleicoptguardresults", &guard_report<Bleic, alglib::minbleicoptguardresults>, state)
       .define_module_function("minbleicoptguardnonc1test0results",
                               &guard_details<Bleic, alglib::optguardnonc1test0report, alglib::minbleicoptguardnonc1test0results>, state)
       .define_module_function("minbleicoptguardnonc1test1results",
                               &guard_details<Bleic, alglib::optguardnonc1test1report, alglib::minbleicoptguardnonc1test1results>, state);
}
}
