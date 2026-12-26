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
using alglib::integer_1d_array;
using alglib::minnsstate;
using alglib::minnsreport;
using Nonsmooth = ReverseCommunication<vector_optimizer::Protocol<minnsstate, alglib::minnsiteration>>;
using SignedLinear = void (*)(minnsstate &, const real_2d_array &, const integer_1d_array &, ae_int_t, alglib::xparams);

Nonsmooth create_analytic(Array initial, Length length)
{
    const auto n = length.value_or(initial.size());
    Nonsmooth::NativeState state{minnsstate{}, n, 1};
    alglib::minnscreate(n, real_vector(initial, n), state.state);
    return Nonsmooth(state);
}

Nonsmooth create_numerical(Array initial, double step, Length length)
{
    const auto n = length.value_or(initial.size());
    Nonsmooth::NativeState state{minnsstate{}, n, 1};
    alglib::minnscreatef(n, real_vector(initial, n), step, state.state);
    return Nonsmooth(state);
}

void set_nonlinear(Nonsmooth &solver, ae_int_t equalities, ae_int_t inequalities)
{
    solver.configure([&](auto &native) {
        if (equalities < 0 || inequalities < 0 || equalities > element_limit - inequalities - 1)
        {
            throw std::invalid_argument("invalid number of nonlinear constraints");
        }
        alglib::minnssetnlc(native.state, equalities, inequalities);
        native.functions = 1 + equalities + inequalities;
    });
}
}

void bind_nonsmooth(Module raw)
{
    define_class_under<Nonsmooth>(raw, "MinNSState");
    define_report<minnsreport>(raw, "MinNSReport")
        .define_method("cerr", [](const minnsreport &report) { return report.cerr; })
        .define_method("lcerr", [](const minnsreport &report) { return report.lcerr; })
        .define_method("nlcerr", [](const minnsreport &report) { return report.nlcerr; })
        .define_method("varidx", [](const minnsreport &report) { return report.varidx; })
        .define_method("funcidx", [](const minnsreport &report) { return report.funcidx; });

    const Arg state("state"), initial("initial");
    const auto callback = Arg("jacobian") = Object(Qnil);
    const auto progress = Arg("progress") = Object(Qnil);
    const auto n = Arg("n") = Length{};
    raw.define_module_function("minnscreate", &create_analytic, initial, n)
       .define_module_function("minnscreatef", &create_numerical, initial, Arg("diff_step"), n)
       .define_module_function("minnssetbc", &configure_bounds<Nonsmooth, alglib::minnssetbc>, state, Arg("lower"), Arg("upper"))
       .define_module_function("minnssetlc", &set_linear_signed<Nonsmooth, static_cast<SignedLinear>(alglib::minnssetlc)>,
                               state, Arg("matrix"), Arg("types"), Arg("count") = Length{})
       .define_module_function("minnssetnlc", &set_nonlinear, state, Arg("equalities"), Arg("inequalities"))
       .define_module_function("minnssetcond", &configure<Nonsmooth, alglib::minnssetcond, double, ae_int_t>,
                               state, Arg("epsx"), Arg("max_iterations"))
       .define_module_function("minnssetscale", &configure_vector<Nonsmooth, alglib::minnssetscale>, state, Arg("scale"))
       .define_module_function("minnssetalgoags", &configure<Nonsmooth, alglib::minnssetalgoags, double, double>,
                               state, Arg("radius"), Arg("penalty"))
       .define_module_function("minnssetxrep", &configure<Nonsmooth, alglib::minnssetxrep, bool>, state, Arg("enabled"))
       .define_module_function("minnsrequesttermination", &terminate<Nonsmooth, alglib::minnsrequesttermination>, state)
       .define_module_function("minnsiteration", &iterate<Nonsmooth>, state, Arg("reply") = Object(Qnil))
       .define_module_function("minnsoptimize", &vector_optimizer::optimize<Nonsmooth>, state, Arg("evaluation"), callback, progress)
       .define_module_function("minnsresults", &results_fresh<Nonsmooth, minnsreport, alglib::minnsresults>, state)
       .define_module_function("minnsresultsbuf", &results_buffer<Nonsmooth, minnsreport, alglib::minnsresultsbuf>, state, Arg("output"))
       .define_module_function("minnsrestartfrom", &restart<Nonsmooth, alglib::minnsrestartfrom>, state, initial);
}
}
