#include "bindings.hpp"
#include "optimization/iterative/batched_optimizer.hpp"
#include "optimization/linear_constraint_inputs.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace iterative_optimizer;
using namespace linear_constraint_inputs;
using alglib::integer_1d_array;
using alglib::real_2d_array;
using alglib::minlmstate;
using alglib::minlmreport;
using LevenbergMarquardt = ReverseCommunication<batched_optimizer::Protocol<minlmstate, alglib::minlmiteration>>;
using SignedLinear = void (*)(minlmstate &, const real_2d_array &, const integer_1d_array &, ae_int_t, alglib::xparams);

LevenbergMarquardt create_analytic(ae_int_t residuals, Array initial, Length length)
{
    const auto n = length.value_or(initial.size());
    LevenbergMarquardt::NativeState state{minlmstate{}, n};
    alglib::minlmcreatevj(n, residuals, real_vector(initial, n), state.state);
    batched_optimizer::start_protocol<alglib_impl::minlmsetprotocolv2>(state.state);
    return LevenbergMarquardt(state);
}

LevenbergMarquardt create_numerical(ae_int_t residuals, Array initial, double step, Length length)
{
    const auto n = length.value_or(initial.size());
    LevenbergMarquardt::NativeState state{minlmstate{}, n};
    alglib::minlmcreatev(n, residuals, real_vector(initial, n), step, state.state);
    batched_optimizer::start_protocol<alglib_impl::minlmsetprotocolv2>(state.state);
    return LevenbergMarquardt(state);
}
}

void bind_levenberg_marquardt(Module raw)
{
    define_class_under<LevenbergMarquardt>(raw, "MinLMState");
    define_class_under<minlmreport>(raw, "MinLMReport")
        .define_method("terminationtype", [](const minlmreport &report) { return report.terminationtype; })
        .define_method("iterationscount", [](const minlmreport &report) { return report.iterationscount; })
        .define_method("f", [](const minlmreport &report) { return report.f; })
        .define_method("nfunc", [](const minlmreport &report) { return report.nfunc; })
        .define_method("njac", [](const minlmreport &report) { return report.njac; })
        .define_method("ngrad", [](const minlmreport &report) { return report.ngrad; })
        .define_method("nhess", [](const minlmreport &report) { return report.nhess; })
        .define_method("ncholesky", [](const minlmreport &report) { return report.ncholesky; });

    const Arg state("state"), initial("initial"), residuals("residuals");
    const auto n = Arg("n") = Length{};
    raw.define_module_function("minlmcreatevj", &create_analytic, residuals, initial, n)
       .define_module_function("minlmcreatev", &create_numerical, residuals, initial, Arg("diff_step"), n)
       .define_module_function("minlmsetcond", &configure<LevenbergMarquardt, alglib::minlmsetcond, double, ae_int_t>,
                               state, Arg("epsx"), Arg("max_iterations"))
       .define_module_function("minlmsetxrep", &configure<LevenbergMarquardt, alglib::minlmsetxrep, bool>, state, Arg("enabled"))
       .define_module_function("minlmsetstpmax", &configure<LevenbergMarquardt, alglib::minlmsetstpmax, double>, state, Arg("max_step"))
       .define_module_function("minlmsetscale", &configure_vector<LevenbergMarquardt, alglib::minlmsetscale>, state, Arg("scale"))
       .define_module_function("minlmsetbc", &configure_bounds<LevenbergMarquardt, alglib::minlmsetbc>, state, Arg("lower"), Arg("upper"))
       .define_module_function("minlmsetlc", &set_linear_signed<LevenbergMarquardt, static_cast<SignedLinear>(alglib::minlmsetlc)>,
                               state, Arg("matrix"), Arg("types"), Arg("count") = Length{})
       .define_module_function("minlmsetacctype", &configure<LevenbergMarquardt, alglib::minlmsetacctype, ae_int_t>,
                               state, Arg("acceleration"))
       .define_module_function("minlmsetnonmonotonicsteps", &configure<LevenbergMarquardt, alglib::minlmsetnonmonotonicsteps, ae_int_t>,
                               state, Arg("count"))
       .define_module_function("minlmsetnumdiff", &configure<LevenbergMarquardt, alglib::minlmsetnumdiff, ae_int_t>,
                               state, Arg("formula"))
       .define_module_function("minlmiteration", &iterate<LevenbergMarquardt>, state, Arg("reply") = Object(Qnil))
       .define_module_function("minlmoptimize", &batched_optimizer::optimize<LevenbergMarquardt>, state, Arg("evaluation"),
                               Arg("jacobian") = Object(Qnil), Arg("progress") = Object(Qnil))
       .define_module_function("minlmoptguardgradient", &configure<LevenbergMarquardt, alglib::minlmoptguardgradient, double>,
                               state, Arg("test_step"))
       .define_module_function("minlmoptguardresults", &guard_report<LevenbergMarquardt, alglib::minlmoptguardresults>, state)
       .define_module_function("minlmresults", &results_fresh<LevenbergMarquardt, minlmreport, alglib::minlmresults>, state)
       .define_module_function("minlmresultsbuf", &results_buffer<LevenbergMarquardt, minlmreport, alglib::minlmresultsbuf>,
                               state, Arg("output"))
       .define_module_function("minlmrestartfrom", &restart<LevenbergMarquardt, alglib::minlmrestartfrom>, state, initial)
       .define_module_function("minlmrequesttermination", &terminate<LevenbergMarquardt, alglib::minlmrequesttermination>, state);
}
}
