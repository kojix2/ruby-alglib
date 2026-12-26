#include "bindings.hpp"
#include "optimization/iterative/scalar_optimizer.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace scalar_optimizer;
using alglib::minbcstate;
using alglib::minbcreport;
using BoundConstrained = ReverseCommunication<Protocol<minbcstate, alglib::minbciteration>>;
using Smoothness = void (*)(minbcstate &, ae_int_t, alglib::xparams);
}

void bind_bound_constrained(Module raw)
{
    define_class_under<BoundConstrained>(raw, "MinBCState");
    define_report<minbcreport>(raw, "MinBCReport")
        .define_method("varidx", [](const minbcreport &report) { return report.varidx; });
    const Arg state("state"), initial("initial"), epsg("epsg"), epsf("epsf"), epsx("epsx");
    const auto n = Arg("n") = Length{};
    raw.define_module_function("minbccreate", &create<BoundConstrained, minbcstate, alglib::minbccreate>, initial, n)
       .define_module_function("minbccreatef", &create_finite_differences<BoundConstrained, minbcstate, alglib::minbccreatef>,
                               initial, Arg("diff_step"), n)
       .define_module_function("minbcsetcond", &configure<BoundConstrained, alglib::minbcsetcond, double, double, double, ae_int_t>,
                               state, epsg, epsf, epsx, Arg("max_iterations"))
       .define_module_function("minbcsetxrep", &configure<BoundConstrained, alglib::minbcsetxrep, bool>, state, Arg("enabled"))
       .define_module_function("minbcsetstpmax", &configure<BoundConstrained, alglib::minbcsetstpmax, double>, state, Arg("max_step"))
       .define_module_function("minbcsetscale", &configure_vector<BoundConstrained, alglib::minbcsetscale>, state, Arg("scale"))
       .define_module_function("minbcsetprecdefault", &configure<BoundConstrained, alglib::minbcsetprecdefault>, state)
       .define_module_function("minbcsetprecscale", &configure<BoundConstrained, alglib::minbcsetprecscale>, state)
       .define_module_function("minbcsetprecdiag", &configure_vector<BoundConstrained, alglib::minbcsetprecdiag>, state, Arg("diagonal"))
       .define_module_function("minbcsetbc", &configure_bounds<BoundConstrained, alglib::minbcsetbc>,
                               state, Arg("lower"), Arg("upper"))
       .define_module_function("minbciteration", &iterate<BoundConstrained>, state, Arg("reply") = Object(Qnil))
       .define_module_function("minbcoptimize", &optimize<BoundConstrained>, state, Arg("objective"), Arg("progress") = Object(Qnil))
       .define_module_function("minbcresults", &results_fresh<BoundConstrained, minbcreport, alglib::minbcresults>, state)
       .define_module_function("minbcresultsbuf", &results_buffer<BoundConstrained, minbcreport, alglib::minbcresultsbuf>,
                               state, Arg("output"))
       .define_module_function("minbcrestartfrom", &restart<BoundConstrained, alglib::minbcrestartfrom>, state, initial)
       .define_module_function("minbcrequesttermination", &terminate<BoundConstrained, alglib::minbcrequesttermination>, state)
       .define_module_function("minbcoptguardgradient", &configure<BoundConstrained, alglib::minbcoptguardgradient, double>,
                               state, Arg("test_step"))
       .define_module_function("minbcoptguardsmoothness",
                               &configure<BoundConstrained, static_cast<Smoothness>(alglib::minbcoptguardsmoothness), ae_int_t>,
                               state, Arg("level") = ae_int_t{1})
       .define_module_function("minbcoptguardresults", &guard_report<BoundConstrained, alglib::minbcoptguardresults>, state)
       .define_module_function("minbcoptguardnonc1test0results",
                               &guard_details<BoundConstrained, alglib::optguardnonc1test0report, alglib::minbcoptguardnonc1test0results>, state)
       .define_module_function("minbcoptguardnonc1test1results",
                               &guard_details<BoundConstrained, alglib::optguardnonc1test1report, alglib::minbcoptguardnonc1test1results>, state);
}
}
