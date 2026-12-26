#include "bindings.hpp"
#include "optimization/linear_constraint_inputs.hpp"
#include "optimization/iterative/vector_optimizer.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace vector_optimizer;
using namespace linear_constraint_inputs;
using alglib::minmostate;
using alglib::minmoreport;
using Multiobjective = ReverseCommunication<vector_optimizer::Protocol<minmostate, alglib::minmoiteration>>;
using DenseLinear = void (*)(minmostate &, const real_2d_array &, const real_1d_array &, const real_1d_array &, ae_int_t, alglib::xparams);

Multiobjective create_analytic(ae_int_t objectives, Array initial, Length length)
{
    const auto n = length.value_or(initial.size());
    Multiobjective::NativeState state{minmostate{}, n, objectives};
    alglib::minmocreate(n, objectives, real_vector(initial, n), state.state);
    return Multiobjective(state);
}

Multiobjective create_numerical(ae_int_t objectives, Array initial, double step, Length length)
{
    const auto n = length.value_or(initial.size());
    Multiobjective::NativeState state{minmostate{}, n, objectives};
    alglib::minmocreatef(n, objectives, real_vector(initial, n), step, state.state);
    return Multiobjective(state);
}

void set_nonlinear(Multiobjective &solver, Array lower, Array upper, Length count)
{
    solver.configure([&](auto &native) {
        const auto n = count.value_or(lower.size());
        const auto objectives = native.state.c_ptr()->m;
        if (n < 0 || n > element_limit - objectives)
        {
            throw std::invalid_argument("invalid number of nonlinear constraints");
        }
        alglib::minmosetnlc2(native.state, real_vector(lower, n), real_vector(upper, n), n);
        native.functions = objectives + n;
    });
}

Array front(Multiobjective &solver)
{
    const auto &native = solver.completed();
    real_2d_array points;
    ae_int_t count;
    minmoreport report;
    alglib::minmoresults(native.state, points, count, report);
    Array result;
    result.push(to_ruby(points));
    result.push(count);
    result.push(std::move(report), true);
    return result;
}
}

void bind_multiobjective(Module raw)
{
    define_class_under<Multiobjective>(raw, "MinMOState");
    define_class_under<minmoreport>(raw, "MinMOReport")
        .define_method("inneriterationscount", [](const minmoreport &report) { return report.inneriterationscount; })
        .define_method("outeriterationscount", [](const minmoreport &report) { return report.outeriterationscount; })
        .define_method("nfev", [](const minmoreport &report) { return report.nfev; })
        .define_method("terminationtype", [](const minmoreport &report) { return report.terminationtype; })
        .define_method("bcerr", [](const minmoreport &report) { return report.bcerr; })
        .define_method("bcidx", [](const minmoreport &report) { return report.bcidx; })
        .define_method("lcerr", [](const minmoreport &report) { return report.lcerr; })
        .define_method("lcidx", [](const minmoreport &report) { return report.lcidx; })
        .define_method("nlcerr", [](const minmoreport &report) { return report.nlcerr; })
        .define_method("nlcidx", [](const minmoreport &report) { return report.nlcidx; });

    const Arg state("state"), initial("initial"), objectives("objectives"), lower("lower"), upper("upper");
    const Arg matrix("matrix"), dense("dense"), sparse("sparse"), coefficients("coefficients");
    const auto n = Arg("n") = Length{};
    const auto count = Arg("count") = Length{};
    raw.define_module_function("minmocreate", &create_analytic, objectives, initial, n)
       .define_module_function("minmocreatef", &create_numerical, objectives, initial, Arg("diff_step"), n)
       .define_module_function("minmosetalgonbi", &configure<Multiobjective, alglib::minmosetalgonbi, ae_int_t, bool>,
                               state, Arg("front_size"), Arg("polish"))
       .define_module_function("minmosetbc", &configure_bounds<Multiobjective, alglib::minmosetbc>, state, lower, upper)
       .define_module_function("minmosetlc2dense", &set_linear_dense<Multiobjective, static_cast<DenseLinear>(alglib::minmosetlc2dense)>,
                               state, matrix, lower, upper, count)
       .define_module_function("minmosetlc2", &set_linear_sparse<Multiobjective, alglib::minmosetlc2>,
                               state, matrix, lower, upper, count)
       .define_module_function("minmosetlc2mixed", &set_linear_mixed<Multiobjective, alglib::minmosetlc2mixed>,
                               state, sparse, dense, lower, upper, Arg("sparse_count") = Length{}, Arg("dense_count") = Length{})
       .define_module_function("minmoaddlc2dense", &add_linear_dense<Multiobjective, alglib::minmoaddlc2dense>,
                               state, coefficients, lower, upper)
       .define_module_function("minmoaddlc2", &add_linear_sparse<Multiobjective, alglib::minmoaddlc2>,
                               state, Arg("indices"), coefficients, lower, upper, count)
       .define_module_function("minmoaddlc2sparsefromdense", &add_linear_dense<Multiobjective, alglib::minmoaddlc2sparsefromdense>,
                               state, coefficients, lower, upper)
       .define_module_function("minmosetnlc2", &set_nonlinear, state, lower, upper, count)
       .define_module_function("minmosetcond", &configure<Multiobjective, alglib::minmosetcond, double, ae_int_t>,
                               state, Arg("epsx"), Arg("max_iterations"))
       .define_module_function("minmosetscale", &configure_vector<Multiobjective, alglib::minmosetscale>, state, Arg("scale"))
       .define_module_function("minmosetxrep", &configure<Multiobjective, alglib::minmosetxrep, bool>, state, Arg("enabled"))
       .define_module_function("minmoiteration", &iterate<Multiobjective>, state, Arg("reply") = Object(Qnil))
       .define_module_function("minmooptimize", &vector_optimizer::optimize<Multiobjective>, state, Arg("evaluation"),
                               Arg("jacobian") = Object(Qnil), Arg("progress") = Object(Qnil))
       .define_module_function("minmoresults", &front, state)
       .define_module_function("minmorequesttermination", &terminate<Multiobjective, alglib::minmorequesttermination>, state)
       .define_module_function("minmorestartfrom", &restart<Multiobjective, alglib::minmorestartfrom>, state, initial);
}
}
