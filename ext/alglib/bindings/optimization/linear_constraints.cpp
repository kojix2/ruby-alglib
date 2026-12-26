#include "bindings.hpp"
#include "optimization/scalar_optimizer.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace scalar_optimizer;
using alglib::minbleicstate;
using alglib::minbleicreport;
using LinearConstraints = ReverseCommunication<Protocol<minbleicstate, alglib::minbleiciteration>>;
using Smoothness = void (*)(minbleicstate &, ae_int_t, alglib::xparams);

void set_linear_constraints(LinearConstraints &solver, Array coefficients, Array types, Length count)
{
    solver.configure([&](auto &native) {
        const auto rows = count.value_or(coefficients.size());
        const auto matrix = real_matrix(coefficients, rows, native.variables + 1);
        const auto kinds = integer_vector(types, rows);
        alglib::minbleicsetlc(native.state, matrix, kinds, rows);
    });
}
}

void bind_linear_constraints(Module raw)
{
    define_class_under<LinearConstraints>(raw, "MinBLEICState");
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
    raw.define_module_function("minbleiccreate", &create<LinearConstraints, minbleicstate, alglib::minbleiccreate>, initial, n)
       .define_module_function("minbleiccreatef", &create_finite_differences<LinearConstraints, minbleicstate, alglib::minbleiccreatef>,
                               initial, Arg("diff_step"), n)
       .define_module_function("minbleicsetcond", &configure<LinearConstraints, alglib::minbleicsetcond, double, double, double, ae_int_t>,
                               state, epsg, epsf, epsx, Arg("max_iterations"))
       .define_module_function("minbleicsetxrep", &configure<LinearConstraints, alglib::minbleicsetxrep, bool>, state, Arg("enabled"))
       .define_module_function("minbleicsetstpmax", &configure<LinearConstraints, alglib::minbleicsetstpmax, double>, state, Arg("max_step"))
       .define_module_function("minbleicsetscale", &configure_vector<LinearConstraints, alglib::minbleicsetscale>, state, Arg("scale"))
       .define_module_function("minbleicsetprecdefault", &configure<LinearConstraints, alglib::minbleicsetprecdefault>, state)
       .define_module_function("minbleicsetprecscale", &configure<LinearConstraints, alglib::minbleicsetprecscale>, state)
       .define_module_function("minbleicsetprecdiag", &configure_vector<LinearConstraints, alglib::minbleicsetprecdiag>, state, Arg("diagonal"))
       .define_module_function("minbleicsetbc", &configure_bounds<LinearConstraints, alglib::minbleicsetbc>,
                               state, Arg("lower"), Arg("upper"))
       .define_module_function("minbleicsetlc", &set_linear_constraints, state, Arg("coefficients"), Arg("types"), Arg("count") = Length{})
       .define_module_function("minbleicsetbarrierwidth", &configure<LinearConstraints, alglib::minbleicsetbarrierwidth, double>, state, Arg("width"))
       .define_module_function("minbleicsetbarrierdecay", &configure<LinearConstraints, alglib::minbleicsetbarrierdecay, double>, state, Arg("decay"))
       .define_module_function("minbleiciteration", &iterate<LinearConstraints>, state, Arg("reply") = Object(Qnil))
       .define_module_function("minbleicoptimize", &optimize<LinearConstraints>, state, Arg("objective"), Arg("progress") = Object(Qnil))
       .define_module_function("minbleicresults", &results_fresh<LinearConstraints, minbleicreport, alglib::minbleicresults>, state)
       .define_module_function("minbleicresultsbuf", &results_buffer<LinearConstraints, minbleicreport, alglib::minbleicresultsbuf>,
                               state, Arg("output"))
       .define_module_function("minbleicrestartfrom", &restart<LinearConstraints, alglib::minbleicrestartfrom>, state, initial)
       .define_module_function("minbleicrequesttermination", &terminate<LinearConstraints, alglib::minbleicrequesttermination>, state)
       .define_module_function("minbleicoptguardgradient", &configure<LinearConstraints, alglib::minbleicoptguardgradient, double>,
                               state, Arg("test_step"))
       .define_module_function("minbleicoptguardsmoothness",
                               &configure<LinearConstraints, static_cast<Smoothness>(alglib::minbleicoptguardsmoothness), ae_int_t>,
                               state, Arg("level") = ae_int_t{1})
       .define_module_function("minbleicoptguardresults", &guard_report<LinearConstraints, alglib::minbleicoptguardresults>, state)
       .define_module_function("minbleicoptguardnonc1test0results",
                               &guard_details<LinearConstraints, alglib::optguardnonc1test0report, alglib::minbleicoptguardnonc1test0results>, state)
       .define_module_function("minbleicoptguardnonc1test1results",
                               &guard_details<LinearConstraints, alglib::optguardnonc1test1report, alglib::minbleicoptguardnonc1test1results>, state);
}
}
