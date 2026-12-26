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
using alglib::minnlcreport;
using alglib::minnlcstate;
using NonlinearConstraints = ReverseCommunication<batched_optimizer::Protocol<minnlcstate, alglib::minnlciteration>>;
using DenseLinear = void (*)(minnlcstate &, const real_2d_array &, const real_1d_array &, const real_1d_array &, ae_int_t, alglib::xparams);
using SignedLinear = void (*)(minnlcstate &, const real_2d_array &, const integer_1d_array &, ae_int_t, alglib::xparams);
using Smoothness = void (*)(minnlcstate &, ae_int_t, alglib::xparams);

void start_protocol(minnlcstate &state, bool sparse)
{
    if (sparse)
    {
        batched_optimizer::start_protocol<alglib_impl::minnlcsetprotocolv2s>(state);
    }
    else
    {
        batched_optimizer::start_protocol<alglib_impl::minnlcsetprotocolv2>(state);
    }
}

NonlinearConstraints create_analytic(Array initial, Length length, bool sparse)
{
    const auto n = length.value_or(initial.size());
    NonlinearConstraints::NativeState state{minnlcstate{}, n};
    alglib::minnlccreate(n, real_vector(initial, n), state.state);
    start_protocol(state.state, sparse);
    return NonlinearConstraints(state);
}

NonlinearConstraints create_numerical(Array initial, double step, Length length)
{
    const auto n = length.value_or(initial.size());
    NonlinearConstraints::NativeState state{minnlcstate{}, n};
    alglib::minnlccreatef(n, real_vector(initial, n), step, state.state);
    start_protocol(state.state, false);
    return NonlinearConstraints(state);
}

void create_analytic_buffer(NonlinearConstraints &solver, Array initial, Length length, bool sparse)
{
    const auto n = length.value_or(initial.size());
    const auto x = real_vector(initial, n);
    solver.restart([&](auto &native) {
        alglib::minnlccreatebuf(n, x, native.state);
        start_protocol(native.state, sparse);
        native.variables = n;
    });
}

void create_numerical_buffer(NonlinearConstraints &solver, Array initial, double step, Length length)
{
    const auto n = length.value_or(initial.size());
    const auto x = real_vector(initial, n);
    solver.restart([&](auto &native) {
        alglib::minnlccreatefbuf(n, x, step, native.state);
        start_protocol(native.state, false);
        native.variables = n;
    });
}

void set_nonlinear_signed(NonlinearConstraints &solver, ae_int_t equalities, ae_int_t inequalities)
{
    solver.configure([&](auto &native) {
        if (equalities < 0 || inequalities < 0 || equalities > element_limit - inequalities - 1)
        {
            throw std::invalid_argument("invalid number of nonlinear constraints");
        }
        alglib::minnlcsetnlc(native.state, equalities, inequalities);
    });
}

void set_nonlinear(NonlinearConstraints &solver, Array lower, Array upper, Length count)
{
    solver.configure([&](auto &native) {
        const auto n = count.value_or(lower.size());
        alglib::minnlcsetnlc2(native.state, real_vector(lower, n), real_vector(upper, n), n);
    });
}
}

void bind_nonlinear_constraints(Module raw)
{
    define_class_under<NonlinearConstraints>(raw, "MinNLCState");
    define_report<minnlcreport>(raw, "MinNLCReport")
        .define_method("f", [](const minnlcreport &r) { return r.f; })
        .define_method("bcerr", [](const minnlcreport &r) { return r.bcerr; })
        .define_method("bcidx", [](const minnlcreport &r) { return r.bcidx; })
        .define_method("lcerr", [](const minnlcreport &r) { return r.lcerr; })
        .define_method("lcidx", [](const minnlcreport &r) { return r.lcidx; })
        .define_method("nlcerr", [](const minnlcreport &r) { return r.nlcerr; })
        .define_method("nlcidx", [](const minnlcreport &r) { return r.nlcidx; })
        .define_method("sclfeaserr", [](const minnlcreport &r) { return r.sclfeaserr; })
        .define_method("lagbc", [](const minnlcreport &r) { return to_ruby(r.lagbc); })
        .define_method("lagbcnz", [](const minnlcreport &r) { return to_ruby(r.lagbcnz); })
        .define_method("laglc", [](const minnlcreport &r) { return to_ruby(r.laglc); })
        .define_method("lagnlc", [](const minnlcreport &r) { return to_ruby(r.lagnlc); })
        .define_method("dbgphase0its", [](const minnlcreport &r) { return r.dbgphase0its; });

    const Arg state("state"), initial("initial"), diff("diff_step"), matrix("matrix"), coefficients("coefficients");
    const Arg lower("lower"), upper("upper"), index("index"), eps("eps"), maxits("max_iterations");
    const auto n = Arg("n") = Length{};
    const auto count = Arg("count") = Length{};
    const auto sparse = Arg("sparse_jacobian") = false;
    raw.define_module_function("minnlccreate", &create_analytic, initial, n, sparse)
       .define_module_function("minnlccreatef", &create_numerical, initial, diff, n)
       .define_module_function("minnlccreatebuf", &create_analytic_buffer, state, initial, n, sparse)
       .define_module_function("minnlccreatefbuf", &create_numerical_buffer, state, initial, diff, n)
       .define_module_function("minnlcsetbc", &configure_bounds<NonlinearConstraints, alglib::minnlcsetbc>, state, lower, upper)
       .define_module_function("minnlcsetlc", &set_linear_signed<NonlinearConstraints, static_cast<SignedLinear>(alglib::minnlcsetlc)>,
                               state, matrix, Arg("types"), count)
       .define_module_function("minnlcsetlc2dense", &set_linear_dense<NonlinearConstraints, static_cast<DenseLinear>(alglib::minnlcsetlc2dense)>,
                               state, matrix, lower, upper, count)
       .define_module_function("minnlcsetlc2", &set_linear_sparse<NonlinearConstraints, alglib::minnlcsetlc2>,
                               state, matrix, lower, upper, count)
       .define_module_function("minnlcsetlc2mixed", &set_linear_mixed<NonlinearConstraints, alglib::minnlcsetlc2mixed>,
                               state, Arg("sparse"), Arg("dense"), lower, upper,
                               Arg("sparse_count") = Length{}, Arg("dense_count") = Length{})
       .define_module_function("minnlcaddlc2dense", &add_linear_dense<NonlinearConstraints, alglib::minnlcaddlc2dense>,
                               state, coefficients, lower, upper)
       .define_module_function("minnlcaddlc2", &add_linear_sparse<NonlinearConstraints, alglib::minnlcaddlc2>,
                               state, Arg("indices"), coefficients, lower, upper, count)
       .define_module_function("minnlcaddlc2sparsefromdense", &add_linear_dense<NonlinearConstraints, alglib::minnlcaddlc2sparsefromdense>,
                               state, coefficients, lower, upper)
       .define_module_function("minnlcsetnlc", &set_nonlinear_signed, state, Arg("equalities"), Arg("inequalities"))
       .define_module_function("minnlcsetnlc2", &set_nonlinear, state, lower, upper, count)
       .define_module_function("minnlcmarkashardnlc", &configure<NonlinearConstraints, alglib::minnlcmarkashardnlc, ae_int_t, bool>,
                               state, index, Arg("hard"))
       .define_module_function("minnlcmarkaslinearvar", &configure<NonlinearConstraints, alglib::minnlcmarkaslinearvar, ae_int_t>,
                               state, index)
       .define_module_function("minnlcsetnumdiff", &configure<NonlinearConstraints, alglib::minnlcsetnumdiff, ae_int_t>,
                               state, Arg("formula"))
       .define_module_function("minnlcsetcond", &configure<NonlinearConstraints, alglib::minnlcsetcond, double, ae_int_t>,
                               state, eps, maxits)
       .define_module_function("minnlcsetcond3", &configure<NonlinearConstraints, alglib::minnlcsetcond3, double, double, ae_int_t>,
                               state, Arg("epsf"), eps, maxits)
       .define_module_function("minnlcsetscale", &configure_vector<NonlinearConstraints, alglib::minnlcsetscale>, state, Arg("scale"))
       .define_module_function("minnlcsetstpmax", &configure<NonlinearConstraints, alglib::minnlcsetstpmax, double>, state, Arg("max_step"))
       .define_module_function("minnlcsetxrep", &configure<NonlinearConstraints, alglib::minnlcsetxrep, bool>, state, Arg("enabled"))
       .define_module_function("minnlcsetalgoaul2", &configure<NonlinearConstraints, alglib::minnlcsetalgoaul2, ae_int_t>,
                               state, Arg("outer_iterations"))
       .define_module_function("minnlcsetalgosl1qp", &configure<NonlinearConstraints, alglib::minnlcsetalgosl1qp>, state)
       .define_module_function("minnlcsetalgosl1qpbfgs", &configure<NonlinearConstraints, alglib::minnlcsetalgosl1qpbfgs>, state)
       .define_module_function("minnlcsetalgosqp", &configure<NonlinearConstraints, alglib::minnlcsetalgosqp>, state)
       .define_module_function("minnlcsetalgoorbit", &configure<NonlinearConstraints, alglib::minnlcsetalgoorbit, double, ae_int_t>,
                               state, Arg("initial_radius"), Arg("max_evaluations"))
       .define_module_function("minnlcsetalgosqpbfgs", &configure<NonlinearConstraints, alglib::minnlcsetalgosqpbfgs>, state)
       .define_module_function("minnlcsetalgogipm2", &configure<NonlinearConstraints, alglib::minnlcsetalgogipm2>, state)
       .define_module_function("minnlcsetalgonlpipm", &configure<NonlinearConstraints, alglib::minnlcsetalgonlpipm, ae_int_t>,
                               state, Arg("memory") = ae_int_t{0})
       .define_module_function("minnlciteration", &iterate<NonlinearConstraints>, state, Arg("reply") = Object(Qnil))
       .define_module_function("minnlcoptimize", &batched_optimizer::optimize<NonlinearConstraints>, state, Arg("evaluation"),
                               Arg("jacobian") = Object(Qnil), Arg("progress") = Object(Qnil))
       .define_module_function("minnlcoptguardgradient", &configure<NonlinearConstraints, alglib::minnlcoptguardgradient, double>,
                               state, Arg("test_step"))
       .define_module_function("minnlcoptguardsmoothness",
                               &configure<NonlinearConstraints, static_cast<Smoothness>(alglib::minnlcoptguardsmoothness), ae_int_t>,
                               state, Arg("level") = ae_int_t{1})
       .define_module_function("minnlcoptguardresults", &guard_report<NonlinearConstraints, alglib::minnlcoptguardresults>, state)
       .define_module_function("minnlcoptguardnonc1test0results",
                               &guard_details<NonlinearConstraints, alglib::optguardnonc1test0report, alglib::minnlcoptguardnonc1test0results>, state)
       .define_module_function("minnlcoptguardnonc1test1results",
                               &guard_details<NonlinearConstraints, alglib::optguardnonc1test1report, alglib::minnlcoptguardnonc1test1results>, state)
       .define_module_function("minnlcresults", &results_fresh<NonlinearConstraints, minnlcreport, alglib::minnlcresults>, state)
       .define_module_function("minnlcresultsbuf", &results_buffer<NonlinearConstraints, minnlcreport, alglib::minnlcresultsbuf>,
                               state, Arg("output"))
       .define_module_function("minnlcrestartfrom", &restart<NonlinearConstraints, alglib::minnlcrestartfrom>, state, initial)
       .define_module_function("minnlcrequesttermination", &terminate<NonlinearConstraints, alglib::minnlcrequesttermination>, state);
}
}
