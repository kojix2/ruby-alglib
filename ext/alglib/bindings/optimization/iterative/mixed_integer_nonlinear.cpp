#include "bindings.hpp"
#include "minlp.h"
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
using alglib::minlpsolverreport;
using alglib::minlpsolverstate;
using MixedInteger = ReverseCommunication<batched_optimizer::Protocol<minlpsolverstate, alglib::minlpsolveriteration>>;
using DenseLinear = void (*)(minlpsolverstate &, const real_2d_array &, const real_1d_array &, const real_1d_array &, ae_int_t, alglib::xparams);
using Nonlinear = void (*)(minlpsolverstate &, const real_1d_array &, const real_1d_array &, ae_int_t, alglib::xparams);

MixedInteger create_integer(Array initial, Length length, bool sparse)
{
    const auto n = length.value_or(initial.size());
    MixedInteger::NativeState state{minlpsolverstate{}, n};
    alglib::minlpsolvercreate(n, real_vector(initial, n), state.state);
    if (sparse)
    {
        batched_optimizer::start_protocol<alglib_impl::minlpsolversetprotocolv2s>(state.state);
    }
    else
    {
        batched_optimizer::start_protocol<alglib_impl::minlpsolversetprotocolv2>(state.state);
    }
    return MixedInteger(state);
}

void set_nonlinear(MixedInteger &solver, Array lower, Array upper, Length count)
{
    solver.configure([&](auto &native) {
        const auto n = count.value_or(lower.size());
        constexpr auto function = static_cast<Nonlinear>(alglib::minlpsolversetnlc2);
        function(native.state, real_vector(lower, n), real_vector(upper, n), n, alglib::xdefault);
    });
}

void add_masked(MixedInteger &solver, double lower, double upper, Array indices, Length count)
{
    solver.configure([&](auto &native) {
        const auto n = count.value_or(indices.size());
        alglib::minlpsolveraddnlc2masked(native.state, lower, upper, integer_vector(indices, n), n);
    });
}

void set_objective_mask(MixedInteger &solver, Array mask)
{
    solver.configure([&](auto &native) {
        alglib::minlpsolversetobjectivemaskdense(native.state, boolean_vector(mask, native.variables));
    });
}
}

void bind_mixed_integer_nonlinear(Module raw)
{
    define_class_under<MixedInteger>(raw, "MinLPSolverState");
    define_class_under<minlpsolverreport>(raw, "MinLPSolverReport")
        .define_method("f", [](const minlpsolverreport &r) { return r.f; })
        .define_method("nfev", [](const minlpsolverreport &r) { return r.nfev; })
        .define_method("nsubproblems", [](const minlpsolverreport &r) { return r.nsubproblems; })
        .define_method("ntreenodes", [](const minlpsolverreport &r) { return r.ntreenodes; })
        .define_method("nnodesbeforefeasibility", [](const minlpsolverreport &r) { return r.nnodesbeforefeasibility; })
        .define_method("terminationtype", [](const minlpsolverreport &r) { return r.terminationtype; })
        .define_method("pdgap", [](const minlpsolverreport &r) { return r.pdgap; });

    const Arg state("state"), initial("initial"), matrix("matrix"), lower("lower"), upper("upper"), index("index");
    const Arg coefficients("coefficients"), indices("indices");
    const auto count = Arg("count") = Length{};
    raw.define_module_function("minlpsolvercreate", &create_integer, initial, Arg("n") = Length{}, Arg("sparse_jacobian") = false)
       .define_module_function("minlpsolversetbc", &configure_bounds<MixedInteger, alglib::minlpsolversetbc>, state, lower, upper)
       .define_module_function("minlpsolversetlc2dense", &set_linear_dense<MixedInteger, static_cast<DenseLinear>(alglib::minlpsolversetlc2dense)>,
                               state, matrix, lower, upper, count)
       .define_module_function("minlpsolversetlc2", &set_linear_sparse<MixedInteger, alglib::minlpsolversetlc2>,
                               state, matrix, lower, upper, count)
       .define_module_function("minlpsolversetlc2mixed", &set_linear_mixed<MixedInteger, alglib::minlpsolversetlc2mixed>,
                               state, Arg("sparse"), Arg("dense"), lower, upper,
                               Arg("sparse_count") = Length{}, Arg("dense_count") = Length{})
       .define_module_function("minlpsolveraddlc2dense", &add_linear_dense<MixedInteger, alglib::minlpsolveraddlc2dense>,
                               state, coefficients, lower, upper)
       .define_module_function("minlpsolveraddlc2", &add_linear_sparse<MixedInteger, alglib::minlpsolveraddlc2>,
                               state, indices, coefficients, lower, upper, count)
       .define_module_function("minlpsolveraddlc2sparsefromdense", &add_linear_dense<MixedInteger, alglib::minlpsolveraddlc2sparsefromdense>,
                               state, coefficients, lower, upper)
       .define_module_function("minlpsolversetnlc2", &set_nonlinear, state, lower, upper, count)
       .define_module_function("minlpsolveraddnlc2", &configure<MixedInteger, alglib::minlpsolveraddnlc2, double, double>,
                               state, lower, upper)
       .define_module_function("minlpsolveraddnlc2masked", &add_masked, state, lower, upper, indices, count)
       .define_module_function("minlpsolversetpdgap", &configure<MixedInteger, alglib::minlpsolversetpdgap, double>, state, Arg("gap"))
       .define_module_function("minlpsolversetbbsyncprofilesmalltree", &configure<MixedInteger, alglib::minlpsolversetbbsyncprofilesmalltree>, state)
       .define_module_function("minlpsolversetbbsyncprofilelargetree", &configure<MixedInteger, alglib::minlpsolversetbbsyncprofilelargetree>, state)
       .define_module_function("minlpsolversetbbsyncsubsolveripm", &configure<MixedInteger, alglib::minlpsolversetbbsyncsubsolveripm, ae_int_t>,
                               state, Arg("memory") = ae_int_t{0})
       .define_module_function("minlpsolversetbbsyncsubsolversqp", &configure<MixedInteger, alglib::minlpsolversetbbsyncsubsolversqp>, state)
       .define_module_function("minlpsolversetctol", &configure<MixedInteger, alglib::minlpsolversetctol, double>, state, Arg("tolerance"))
       .define_module_function("minlpsolversetsubsolverepsf", &configure<MixedInteger, alglib::minlpsolversetsubsolverepsf, double>,
                               state, Arg("epsf"))
       .define_module_function("minlpsolversetsubsolverepsx", &configure<MixedInteger, alglib::minlpsolversetsubsolverepsx, double>,
                               state, Arg("epsx"))
       .define_module_function("minlpsolverfavorinternalparallelism", &configure<MixedInteger, alglib::minlpsolverfavorinternalparallelism>, state)
       .define_module_function("minlpsolvercautiousinternalparallelism", &configure<MixedInteger, alglib::minlpsolvercautiousinternalparallelism>,
                               state)
       .define_module_function("minlpsolvernoadaptiveinternalparallelism", &configure<MixedInteger, alglib::minlpsolvernoadaptiveinternalparallelism>,
                               state)
       .define_module_function("minlpsolversetintkth", &configure<MixedInteger, alglib::minlpsolversetintkth, ae_int_t>, state, index)
       .define_module_function("minlpsolvermarkaslinearvar", &configure<MixedInteger, alglib::minlpsolvermarkaslinearvar, ae_int_t>, state, index)
       .define_module_function("minlpsolversetobjectivemaskdense", &set_objective_mask, state, Arg("mask"))
       .define_module_function("minlpsolversetscale", &configure_vector<MixedInteger, alglib::minlpsolversetscale>, state, Arg("scale"))
       .define_module_function("minlpsolversetalgobbsync", &configure<MixedInteger, alglib::minlpsolversetalgobbsync, ae_int_t>,
                               state, Arg("group_size"))
       .define_module_function("minlpsolversetalgomivns", &configure<MixedInteger, alglib::minlpsolversetalgomivns, ae_int_t, ae_int_t, ae_int_t>,
                               state, Arg("budget"), Arg("max_neighborhood"), Arg("batch_size"))
       .define_module_function("minlpsolversetmultistarts", &configure<MixedInteger, alglib::minlpsolversetmultistarts, ae_int_t>,
                               state, Arg("starts"))
       .define_module_function("minlpsolversettimeout", &configure<MixedInteger, alglib::minlpsolversettimeout, double>, state, Arg("seconds"))
       .define_module_function("minlpsolveriteration", &iterate<MixedInteger>, state, Arg("reply") = Object(Qnil))
       .define_module_function("minlpsolveroptimize", &batched_optimizer::optimize<MixedInteger>, state, Arg("evaluation"),
                               Arg("jacobian") = Object(Qnil), Arg("progress") = Object(Qnil))
       .define_module_function("minlpsolverrestartfrom", &restart<MixedInteger, alglib::minlpsolverrestartfrom>, state, initial)
       .define_module_function("minlpsolverresults", &results_fresh<MixedInteger, minlpsolverreport, alglib::minlpsolverresults>, state)
       .define_module_function("minlpsolverresultsbuf", &results_buffer<MixedInteger, minlpsolverreport, alglib::minlpsolverresultsbuf>,
                               state, Arg("output"));
}
}
