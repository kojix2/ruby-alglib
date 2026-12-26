#include "bindings.hpp"
#include "optimization/iterative/scalar_optimizer.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace scalar_optimizer;
using alglib::mincgstate;
using alglib::mincgreport;
using ConjugateGradient = ReverseCommunication<Protocol<mincgstate, alglib::mincgiteration>>;
using Smoothness = void (*)(mincgstate &, ae_int_t, alglib::xparams);
}

void bind_conjugate_gradient(Module raw)
{
    define_class_under<ConjugateGradient>(raw, "MinCGState");
    define_report<mincgreport>(raw, "MinCGReport");
    const Arg state("state"), initial("initial"), epsg("epsg"), epsf("epsf"), epsx("epsx");
    const auto n = Arg("n") = Length{};
    raw.define_module_function("mincgcreate", &create<ConjugateGradient, mincgstate, alglib::mincgcreate>, initial, n)
       .define_module_function("mincgcreatef", &create_finite_differences<ConjugateGradient, mincgstate, alglib::mincgcreatef>,
                               initial, Arg("diff_step"), n)
       .define_module_function("mincgsetcond", &configure<ConjugateGradient, alglib::mincgsetcond, double, double, double, ae_int_t>,
                               state, epsg, epsf, epsx, Arg("max_iterations"))
       .define_module_function("mincgsetxrep", &configure<ConjugateGradient, alglib::mincgsetxrep, bool>, state, Arg("enabled"))
       .define_module_function("mincgsetstpmax", &configure<ConjugateGradient, alglib::mincgsetstpmax, double>, state, Arg("max_step"))
       .define_module_function("mincgsetscale", &configure_vector<ConjugateGradient, alglib::mincgsetscale>, state, Arg("scale"))
       .define_module_function("mincgsetprecdefault", &configure<ConjugateGradient, alglib::mincgsetprecdefault>, state)
       .define_module_function("mincgsetprecscale", &configure<ConjugateGradient, alglib::mincgsetprecscale>, state)
       .define_module_function("mincgsetprecdiag", &configure_vector<ConjugateGradient, alglib::mincgsetprecdiag>, state, Arg("diagonal"))
       .define_module_function("mincgsetcgtype", &configure<ConjugateGradient, alglib::mincgsetcgtype, ae_int_t>, state, Arg("algorithm"))
       .define_module_function("mincgsuggeststep", &configure<ConjugateGradient, alglib::mincgsuggeststep, double>, state, Arg("step"))
       .define_module_function("mincgiteration", &iterate<ConjugateGradient>, state, Arg("reply") = Object(Qnil))
       .define_module_function("mincgoptimize", &optimize<ConjugateGradient>, state, Arg("objective"), Arg("progress") = Object(Qnil))
       .define_module_function("mincgresults", &results_fresh<ConjugateGradient, mincgreport, alglib::mincgresults>, state)
       .define_module_function("mincgresultsbuf", &results_buffer<ConjugateGradient, mincgreport, alglib::mincgresultsbuf>,
                               state, Arg("output"))
       .define_module_function("mincgrestartfrom", &restart<ConjugateGradient, alglib::mincgrestartfrom>, state, initial)
       .define_module_function("mincgrequesttermination", &terminate<ConjugateGradient, alglib::mincgrequesttermination>, state)
       .define_module_function("mincgoptguardgradient", &configure<ConjugateGradient, alglib::mincgoptguardgradient, double>,
                               state, Arg("test_step"))
       .define_module_function("mincgoptguardsmoothness",
                               &configure<ConjugateGradient, static_cast<Smoothness>(alglib::mincgoptguardsmoothness), ae_int_t>,
                               state, Arg("level") = ae_int_t{1})
       .define_module_function("mincgoptguardresults", &guard_report<ConjugateGradient, alglib::mincgoptguardresults>, state)
       .define_module_function("mincgoptguardnonc1test0results",
                               &guard_details<ConjugateGradient, alglib::optguardnonc1test0report, alglib::mincgoptguardnonc1test0results>, state)
       .define_module_function("mincgoptguardnonc1test1results",
                               &guard_details<ConjugateGradient, alglib::optguardnonc1test1report, alglib::mincgoptguardnonc1test1results>, state);
}
}
