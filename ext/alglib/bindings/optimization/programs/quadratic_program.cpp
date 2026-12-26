#include "bindings.hpp"
#include "linear_algebra/sparse/sparse_inputs.hpp"
#include "optimization/programs/quadratic_program.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace mathematical_program;
using alglib::sparsematrix;
using alglib::minqpreport;
using alglib::qpxproblem;

void dense_objective(QuadraticProgram &program, Array matrix, bool upper)
{
    const auto n = program.variables;
    configure<QuadraticProgram, alglib::minqpsetquadraticterm>(program, real_matrix(matrix, n, n), upper);
}

void sparse_objective(QuadraticProgram &program, const sparsematrix &matrix, bool upper)
{
    require_initialized_crs(matrix);
    configure<QuadraticProgram, alglib::minqpsetquadratictermsparse>(program, matrix, upper);
}

qpxproblem export_problem(QuadraticProgram &program)
{
    qpxproblem result;
    alglib::minqpexport(program.native, result);
    return result;
}

QuadraticProgram import_problem(qpxproblem &problem)
{
    QuadraticProgram result{alglib::minqpstate{}, alglib::qpxproblemgetn(problem)};
    alglib::minqpimport(problem, result.native);
    return result;
}
}

void bind_quadratic_program(Module raw)
{
    define_class_under<QuadraticProgram>(raw, "MinQPState");
    define_class_under<minqpreport>(raw, "MinQPReport")
        .define_method("inneriterationscount", [](const minqpreport &report) { return report.inneriterationscount; })
        .define_method("outeriterationscount", [](const minqpreport &report) { return report.outeriterationscount; })
        .define_method("nmv", [](const minqpreport &report) { return report.nmv; })
        .define_method("ncholesky", [](const minqpreport &report) { return report.ncholesky; })
        .define_method("terminationtype", [](const minqpreport &report) { return report.terminationtype; })
        .define_method("f", [](const minqpreport &report) { return report.f; })
        .define_method("lagbc", [](const minqpreport &report) { return to_ruby(report.lagbc); })
        .define_method("laglc", [](const minqpreport &report) { return to_ruby(report.laglc); })
        .define_method("lagqc", [](const minqpreport &report) { return to_ruby(report.lagqc); });

    const Arg state("state"), matrix("matrix"), upper("upper"), lower("lower");
    const auto eps = Arg("eps") = 0.0;
    raw.define_module_function("minqpcreate", &create<QuadraticProgram, alglib::minqpcreate>, Arg("n"))
       .define_module_function("minqpsetlinearterm", &set_vector<QuadraticProgram, alglib::minqpsetlinearterm>, state, Arg("linear"))
       .define_module_function("minqpsetquadraticterm", &dense_objective, state, matrix, upper)
       .define_module_function("minqpsetquadratictermsparse", &sparse_objective, state, matrix, upper)
       .define_module_function("minqpsetstartingpoint", &set_vector<QuadraticProgram, alglib::minqpsetstartingpoint>, state, Arg("point"))
       .define_module_function("minqpsetorigin", &set_vector<QuadraticProgram, alglib::minqpsetorigin>, state, Arg("origin"))
       .define_module_function("minqpsetscale", &set_vector<QuadraticProgram, alglib::minqpsetscale>, state, Arg("scale"))
       .define_module_function("minqpsetscaleautodiag", &configure<QuadraticProgram, alglib::minqpsetscaleautodiag>, state)
       .define_module_function("minqpsetbc", &set_bounds<QuadraticProgram, alglib::minqpsetbc>, state, lower, upper)
       .define_module_function("minqpsetbcall", &configure<QuadraticProgram, alglib::minqpsetbcall, double, double>, state, lower, upper)
       .define_module_function("minqpsetbci", &configure<QuadraticProgram, alglib::minqpsetbci, ae_int_t, double, double>,
                               state, Arg("index"), lower, upper)
       .define_module_function("minqpsetalgodenseaul",
                               &configure<QuadraticProgram, alglib::minqpsetalgodenseaul, double, double, ae_int_t>,
                               state, Arg("epsx"), Arg("rho"), Arg("outer_iterations"))
       .define_module_function("minqpsetalgodenseipm", &configure<QuadraticProgram, alglib::minqpsetalgodenseipm, double>, state, eps)
       .define_module_function("minqpsetalgosparseipm", &configure<QuadraticProgram, alglib::minqpsetalgosparseipm, double>, state, eps)
       .define_module_function("minqpsetalgodensegenipm", &configure<QuadraticProgram, alglib::minqpsetalgodensegenipm, double>, state, eps)
       .define_module_function("minqpsetalgosparsegenipm", &configure<QuadraticProgram, alglib::minqpsetalgosparsegenipm, double>, state, eps)
       .define_module_function("minqpsetalgohybridgenipm",
                               &configure<QuadraticProgram, alglib::minqpsetalgohybridgenipm, double, ae_int_t, ae_int_t>,
                               state, Arg("eps"), Arg("memory"), Arg("max_off_diagonal"))
       .define_module_function("minqpsetalgosparseecqp", &configure<QuadraticProgram, alglib::minqpsetalgosparseecqp>, state)
       .define_module_function("minqpsetalgoquickqp",
                               &configure<QuadraticProgram, alglib::minqpsetalgoquickqp, double, double, double, ae_int_t, bool>,
                               state, Arg("epsg"), Arg("epsf"), Arg("epsx"), Arg("outer_iterations"), Arg("use_newton"))
       .define_module_function("minqpoptimize", &optimize<QuadraticProgram, alglib::minqpoptimize>, state)
       .define_module_function("minqpresults", &results_fresh<QuadraticProgram, minqpreport, alglib::minqpresults>, state)
       .define_module_function("minqpresultsbuf", &results_buffer<QuadraticProgram, minqpreport, alglib::minqpresultsbuf>,
                               state, Arg("output"))
       .define_module_function("minqpexport", &export_problem, state)
       .define_module_function("minqpimport", &import_problem, Arg("problem"));
}
}
