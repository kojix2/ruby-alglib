#include "bindings.hpp"
#include "optimization/linear_constraint_inputs.hpp"
#include "optimization/programs/mathematical_program.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace mathematical_program;
using namespace linear_constraint_inputs;
using alglib::minlpreport;
using alglib::minlpstate;
using LinearProgram = Program<minlpstate>;
using SignedLinear = void (*)(minlpstate &, const real_2d_array &, const alglib::integer_1d_array &, ae_int_t, alglib::xparams);
using DenseLinear = void (*)(minlpstate &, const real_2d_array &, const real_1d_array &, const real_1d_array &, ae_int_t, alglib::xparams);
using InteriorPoint = void (*)(minlpstate &, double, alglib::xparams);
}

void bind_linear_program(Module raw)
{
    define_class_under<LinearProgram>(raw, "MinLPState");
    define_class_under<minlpreport>(raw, "MinLPReport")
        .define_method("f", [](const minlpreport &report) { return report.f; })
        .define_method("lagbc", [](const minlpreport &report) { return to_ruby(report.lagbc); })
        .define_method("laglc", [](const minlpreport &report) { return to_ruby(report.laglc); })
        .define_method("y", [](const minlpreport &report) { return to_ruby(report.y); })
        .define_method("stats", [](const minlpreport &report) { return to_ruby(report.stats); })
        .define_method("primalerror", [](const minlpreport &report) { return report.primalerror; })
        .define_method("dualerror", [](const minlpreport &report) { return report.dualerror; })
        .define_method("slackerror", [](const minlpreport &report) { return report.slackerror; })
        .define_method("iterationscount", [](const minlpreport &report) { return report.iterationscount; })
        .define_method("terminationtype", [](const minlpreport &report) { return report.terminationtype; });

    const Arg state("state"), coefficients("coefficients"), lower("lower"), upper("upper");
    const auto count = Arg("count") = Length{};
    raw.define_module_function("minlpcreate", &create<LinearProgram, alglib::minlpcreate>, Arg("n"))
       .define_module_function("minlpsetcost", &set_vector<LinearProgram, alglib::minlpsetcost>, state, Arg("cost"))
       .define_module_function("minlpsetscale", &set_vector<LinearProgram, alglib::minlpsetscale>, state, Arg("scale"))
       .define_module_function("minlpsetalgodss", &configure<LinearProgram, alglib::minlpsetalgodss, double>,
                               state, Arg("eps") = 0.0)
       .define_module_function("minlpsetalgoipm", &configure<LinearProgram, static_cast<InteriorPoint>(alglib::minlpsetalgoipm), double>,
                               state, Arg("eps") = 0.0)
       .define_module_function("minlpsetbc", &set_bounds<LinearProgram, alglib::minlpsetbc>, state, lower, upper)
       .define_module_function("minlpsetbcall", &configure<LinearProgram, alglib::minlpsetbcall, double, double>, state, lower, upper)
       .define_module_function("minlpsetbci", &configure<LinearProgram, alglib::minlpsetbci, ae_int_t, double, double>,
                               state, Arg("index"), lower, upper)
       .define_module_function("minlpsetlc", &set_linear_signed<LinearProgram, static_cast<SignedLinear>(alglib::minlpsetlc)>,
                               state, coefficients, Arg("types"), count)
       .define_module_function("minlpsetlc2dense", &set_linear_dense<LinearProgram, static_cast<DenseLinear>(alglib::minlpsetlc2dense)>,
                               state, coefficients, lower, upper, count)
       .define_module_function("minlpsetlc2", &set_linear_sparse<LinearProgram, alglib::minlpsetlc2>,
                               state, coefficients, lower, upper, count)
       .define_module_function("minlpaddlc2dense", &add_linear_dense<LinearProgram, alglib::minlpaddlc2dense>,
                               state, coefficients, lower, upper)
       .define_module_function("minlpaddlc2", &add_linear_sparse<LinearProgram, alglib::minlpaddlc2>,
                               state, Arg("indices"), coefficients, lower, upper, count)
       .define_module_function("minlpoptimize", &optimize<LinearProgram, alglib::minlpoptimize>, state)
       .define_module_function("minlpresults", &results_fresh<LinearProgram, minlpreport, alglib::minlpresults>, state)
       .define_module_function("minlpresultsbuf", &results_buffer<LinearProgram, minlpreport, alglib::minlpresultsbuf>,
                               state, Arg("output"));
}
}
