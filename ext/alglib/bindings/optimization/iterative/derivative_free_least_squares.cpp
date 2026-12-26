#include "bindings.hpp"
#include "optimization/iterative/batched_optimizer.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace iterative_optimizer;
using alglib::nlsstate;
using alglib::nlsreport;
using LeastSquares = ReverseCommunication<batched_optimizer::Protocol<nlsstate, alglib::nlsiteration>>;
using Algorithm = void (*)(nlsstate &, ae_int_t, alglib::xparams);

LeastSquares create_least_squares(ae_int_t residuals, Array initial, Length length)
{
    const auto n = length.value_or(initial.size());
    LeastSquares::NativeState state{nlsstate{}, n};
    alglib::nlscreatedfo(n, residuals, real_vector(initial, n), state.state);
    batched_optimizer::start_protocol<alglib_impl::nlssetprotocolv2>(state.state);
    return LeastSquares(state);
}
}

void bind_derivative_free_least_squares(Module raw)
{
    define_class_under<LeastSquares>(raw, "NLSState");
    define_class_under<nlsreport>(raw, "NLSReport")
        .define_method("terminationtype", [](const nlsreport &report) { return report.terminationtype; })
        .define_method("iterationscount", [](const nlsreport &report) { return report.iterationscount; })
        .define_method("nfunc", [](const nlsreport &report) { return report.nfunc; });

    const Arg state("state"), initial("initial");
    const auto restarts = Arg("noisy_restarts") = ae_int_t{0};
    raw.define_module_function("nlscreatedfo", &create_least_squares, Arg("residuals"), initial, Arg("n") = Length{})
       .define_module_function("nlssetalgo2ps", &configure<LeastSquares, static_cast<Algorithm>(alglib::nlssetalgo2ps), ae_int_t>,
                               state, restarts)
       .define_module_function("nlssetalgodfolsa", &configure<LeastSquares, static_cast<Algorithm>(alglib::nlssetalgodfolsa), ae_int_t>,
                               state, restarts)
       .define_module_function("nlssetcond", &configure<LeastSquares, alglib::nlssetcond, double, ae_int_t>,
                               state, Arg("epsx"), Arg("max_iterations"))
       .define_module_function("nlssetxrep", &configure<LeastSquares, alglib::nlssetxrep, bool>, state, Arg("enabled"))
       .define_module_function("nlssetscale", &configure_vector<LeastSquares, alglib::nlssetscale>, state, Arg("scale"))
       .define_module_function("nlssetbc", &configure_bounds<LeastSquares, alglib::nlssetbc>, state, Arg("lower"), Arg("upper"))
       .define_module_function("nlsiteration", &iterate<LeastSquares>, state, Arg("reply") = Object(Qnil))
       .define_module_function("nlsoptimize", &batched_optimizer::optimize<LeastSquares>, state, Arg("evaluation"),
                               Arg("jacobian") = Object(Qnil), Arg("progress") = Object(Qnil))
       .define_module_function("nlsresults", &results_fresh<LeastSquares, nlsreport, alglib::nlsresults>, state)
       .define_module_function("nlsresultsbuf", &results_buffer<LeastSquares, nlsreport, alglib::nlsresultsbuf>, state, Arg("output"))
       .define_module_function("nlsrestartfrom", &restart<LeastSquares, alglib::nlsrestartfrom>, state, initial)
       .define_module_function("nlsrequesttermination", &terminate<LeastSquares, alglib::nlsrequesttermination>, state);
}
}
