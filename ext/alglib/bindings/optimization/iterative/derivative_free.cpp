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
using alglib::real_2d_array;
using alglib::mindfstate;
using alglib::mindfreport;
using DerivativeFree = ReverseCommunication<batched_optimizer::Protocol<mindfstate, alglib::mindfiteration>>;
using DenseLinear = void (*)(mindfstate &, const real_2d_array &, const real_1d_array &, const real_1d_array &, ae_int_t, alglib::xparams);
using DifferentialEvolution = void (*)(mindfstate &, ae_int_t, ae_int_t, alglib::xparams);

DerivativeFree create_derivative_free(Array initial, Length length)
{
    const auto n = length.value_or(initial.size());
    DerivativeFree::NativeState state{mindfstate{}, n};
    alglib::mindfcreate(n, real_vector(initial, n), state.state);
    batched_optimizer::start_protocol<alglib_impl::mindfsetprotocolv2>(state.state);
    return DerivativeFree(state);
}

void set_nonlinear(DerivativeFree &solver, Array lower, Array upper, Length count)
{
    solver.configure([&](auto &state) {
        const auto n = count.value_or(lower.size());
        alglib::mindfsetnlc2(state.state, real_vector(lower, n), real_vector(upper, n), n);
    });
}
}

void bind_derivative_free(Module raw)
{
    define_class_under<DerivativeFree>(raw, "MinDFState");
    define_report<mindfreport>(raw, "MinDFReport")
        .define_method("f", [](const mindfreport &report) { return report.f; })
        .define_method("bcerr", [](const mindfreport &report) { return report.bcerr; })
        .define_method("lcerr", [](const mindfreport &report) { return report.lcerr; })
        .define_method("nlcerr", [](const mindfreport &report) { return report.nlcerr; })
        .define_method("timetotal", [](const mindfreport &report) { return report.timetotal; })
        .define_method("timesolver", [](const mindfreport &report) { return report.timesolver; })
        .define_method("timecallback", [](const mindfreport &report) { return report.timecallback; });

    const Arg state("state"), epsf("epsf"), lower("lower"), upper("upper"), epochs("epochs");
    const auto count = Arg("count") = Length{};
    const auto population = Arg("population") = ae_int_t{0};
    raw.define_module_function("mindfcreate", &create_derivative_free, Arg("initial"), Arg("n") = Length{})
       .define_module_function("mindfsetbc", &configure_bounds<DerivativeFree, alglib::mindfsetbc>, state, lower, upper)
       .define_module_function("mindfsetlc2dense", &set_linear_dense<DerivativeFree, static_cast<DenseLinear>(alglib::mindfsetlc2dense)>,
                               state, Arg("matrix"), lower, upper, count)
       .define_module_function("mindfsetnlc2", &set_nonlinear, state, lower, upper, count)
       .define_module_function("mindfsetcondfx", &configure<DerivativeFree, alglib::mindfsetcondfx, double, double>,
                               state, epsf, Arg("epsx"))
       .define_module_function("mindfsetcondf", &configure<DerivativeFree, alglib::mindfsetcondf, double>, state, epsf)
       .define_module_function("mindfsetscale", &configure_vector<DerivativeFree, alglib::mindfsetscale>, state, Arg("scale"))
       .define_module_function("mindfsetxrep", &configure<DerivativeFree, alglib::mindfsetxrep, bool>, state, Arg("enabled"))
       .define_module_function("mindfusetimers", &configure<DerivativeFree, alglib::mindfusetimers, bool>, state, Arg("enabled"))
       .define_module_function("mindfrequesttermination", &terminate<DerivativeFree, alglib::mindfrequesttermination>, state)
       .define_module_function("mindfsetseed", &configure<DerivativeFree, alglib::mindfsetseed, ae_int_t>, state, Arg("seed"))
       .define_module_function("mindfsetalgogdemo",
                               &configure<DerivativeFree, static_cast<DifferentialEvolution>(alglib::mindfsetalgogdemo), ae_int_t, ae_int_t>,
                               state, epochs, population)
       .define_module_function("mindfsetgdemoprofilerobust", &configure<DerivativeFree, alglib::mindfsetgdemoprofilerobust>, state)
       .define_module_function("mindfsetgdemoprofilequick", &configure<DerivativeFree, alglib::mindfsetgdemoprofilequick>, state)
       .define_module_function("mindfsetgdemopenalty", &configure<DerivativeFree, alglib::mindfsetgdemopenalty, double, double>,
                               state, Arg("linear_penalty"), Arg("quadratic_penalty"))
       .define_module_function("mindfsetalgogdemofixed",
                               &configure<DerivativeFree, alglib::mindfsetalgogdemofixed, ae_int_t, ae_int_t, double, double, ae_int_t>,
                               state, epochs, Arg("strategy"), Arg("crossover"), Arg("weight"), population)
       .define_module_function("mindfiteration", &iterate<DerivativeFree>, state, Arg("reply") = Object(Qnil))
       .define_module_function("mindfoptimize", [](DerivativeFree &solver, Object evaluation, Object progress) {
           batched_optimizer::optimize(solver, evaluation, Object(Qnil), progress);
       }, state, Arg("evaluation"), Arg("progress") = Object(Qnil))
       .define_module_function("mindfresults", &results_fresh<DerivativeFree, mindfreport, alglib::mindfresults>, state)
       .define_module_function("mindfresultsbuf", &results_buffer<DerivativeFree, mindfreport, alglib::mindfresultsbuf>,
                               state, Arg("output"));
}
}
