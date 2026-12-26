#include "bindings.hpp"
#include "linear_algebra/sparse/sparse_inputs.hpp"
#include "linear_algebra/sparse/sparse_solution.hpp"
#include <ruby/thread.h>
#include <exception>
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::lincgreport;
using alglib::linlsqrreport;
using alglib::real_1d_array;
using alglib::sparsematrix;

struct LinCGState
{
    alglib::lincgstate native;
    ae_int_t order = 0;
    bool solved = false;

    void require_available() const {}
};

struct LinLSQRState
{
    alglib::linlsqrstate native;
    ae_int_t rows = 0;
    ae_int_t columns = 0;
    bool active = false;
    bool solved = false;

    void require_available() const
    {
        if (active)
        {
            throw std::runtime_error("the LSQR solver is active");
        }
    }
};

void check_matrix(const sparsematrix &matrix, ae_int_t rows, ae_int_t columns)
{
    if (alglib::sparsegetnrows(matrix) != rows || alglib::sparsegetncols(matrix) != columns)
    {
        throw std::invalid_argument("sparse matrix dimensions must match the solver state");
    }
    if (!alglib::sparseiscrs(matrix) && !alglib::sparseissks(matrix))
    {
        throw std::invalid_argument("solver requires a CRS or SKS sparse matrix");
    }
    require_initialized_crs(matrix);
}

template <auto function, typename State, typename... Args>
void configure(State &state, Args... args)
{
    state.require_available();
    function(state.native, args..., alglib::xdefault);
}

LinCGState create_cg(ae_int_t order)
{
    LinCGState state;
    alglib::lincgcreate(order, state.native);
    state.order = order;
    return state;
}

void cg_starting_point(LinCGState &state, Array input)
{
    alglib::lincgsetstartingpoint(state.native, real_vector(input, state.order));
}

void solve_cg(LinCGState &state, const sparsematrix &matrix, bool upper, Array rhs)
{
    const auto b = real_vector(rhs, state.order);
    check_matrix(matrix, state.order, state.order);
    state.solved = false;
    alglib::lincgsolvesparse(state.native, matrix, upper, b);
    state.solved = true;
}

void check_lsqr_dimensions(ae_int_t rows, ae_int_t columns)
{
    if (rows <= 0 || columns <= 0 || rows > std::numeric_limits<ae_int_t>::max() - columns)
    {
        throw std::invalid_argument("invalid LSQR dimensions");
    }
}

LinLSQRState create_lsqr(ae_int_t rows, ae_int_t columns)
{
    check_lsqr_dimensions(rows, columns);
    LinLSQRState state;
    alglib::linlsqrcreate(rows, columns, state.native);
    state.rows = rows;
    state.columns = columns;
    return state;
}

void resize_lsqr(ae_int_t rows, ae_int_t columns, LinLSQRState &state)
{
    state.require_available();
    check_lsqr_dimensions(rows, columns);
    state.solved = false;
    alglib::linlsqrcreatebuf(rows, columns, state.native);
    state.rows = rows;
    state.columns = columns;
}

struct LSQRRun
{
    alglib::linlsqrstate &state;
    const sparsematrix &matrix;
    const real_1d_array &rhs;
    std::exception_ptr failure;
};

void *run_lsqr(void *input)
{
    auto &run = *static_cast<LSQRRun *>(input);
    try
    {
        alglib::linlsqrsolvesparse(run.state, run.matrix, run.rhs);
    }
    catch (...)
    {
        run.failure = std::current_exception();
    }
    return nullptr;
}

void solve_lsqr(LinLSQRState &state, const sparsematrix &matrix, Array rhs)
{
    const auto b = real_vector(rhs, state.rows);
    state.require_available();
    check_matrix(matrix, state.rows, state.columns);

    // Other Ruby threads may inspect the iteration count or request
    // termination. A private matrix copy also isolates their matrix edits.
    const sparsematrix snapshot(matrix);
    LSQRRun run{state.native, snapshot, b, {}};
    state.solved = false;
    state.active = true;
    try
    {
        Rice::detail::protect(rb_thread_call_without_gvl, &run_lsqr, static_cast<void *>(&run),
                              static_cast<rb_unblock_function_t *>(nullptr), static_cast<void *>(nullptr));
    }
    catch (...)
    {
        state.active = false;
        throw;
    }
    state.active = false;
    if (run.failure)
    {
        std::rethrow_exception(run.failure);
    }
    state.solved = true;
}

template <auto function, typename State, typename Report>
Array results(const State &state)
{
    state.require_available();
    if (!state.solved)
    {
        throw std::runtime_error("results require a completed sparse solve");
    }
    real_1d_array solution;
    Report report;
    function(state.native, solution, report, alglib::xdefault);
    return sparse_solution(solution, std::move(report));
}

ae_int_t lsqr_iterations(const LinLSQRState &state)
{
    return alglib::linlsqrpeekiterationscount(state.native);
}

void request_lsqr_termination(LinLSQRState &state)
{
    alglib::linlsqrrequesttermination(state.native);
}

template <typename Report>
auto define_report(Module raw, const char *name)
{
    return define_class_under<Report>(raw, name)
        .define_method("terminationtype", [](const Report &report) { return report.terminationtype; })
        .define_method("iterationscount", [](const Report &report) { return report.iterationscount; })
        .define_method("nmv", [](const Report &report) { return report.nmv; });
}
}

void bind_sparse_krylov_solvers(Module raw)
{
    define_class_under<LinCGState>(raw, "LinCGState");
    define_class_under<LinLSQRState>(raw, "LinLSQRState");
    define_report<lincgreport>(raw, "LinCGReport")
        .define_method("r2", [](const lincgreport &report) { return report.r2; });
    define_report<linlsqrreport>(raw, "LinLSQRReport");

    const Arg state("state"), matrix("matrix"), rhs("rhs"), enabled("enabled");
    const auto limit = Arg("max_iterations") = ae_int_t{0};
    raw.define_module_function("lincgcreate", &create_cg, Arg("n"))
       .define_module_function("lincgsetstartingpoint", &cg_starting_point, state, Arg("starting_point"))
       .define_module_function("lincgsetprecunit", &configure<alglib::lincgsetprecunit, LinCGState>, state)
       .define_module_function("lincgsetprecdiag", &configure<alglib::lincgsetprecdiag, LinCGState>, state)
       .define_module_function("lincgsetcond", &configure<alglib::lincgsetcond, LinCGState, double, ae_int_t>,
                               state, Arg("eps"), limit)
       .define_module_function("lincgsetrestartfreq", &configure<alglib::lincgsetrestartfreq, LinCGState, ae_int_t>,
                               state, Arg("frequency"))
       .define_module_function("lincgsetrupdatefreq", &configure<alglib::lincgsetrupdatefreq, LinCGState, ae_int_t>,
                               state, Arg("frequency"))
       .define_module_function("lincgsetxrep", &configure<alglib::lincgsetxrep, LinCGState, bool>, state, enabled)
       .define_module_function("lincgsolvesparse", &solve_cg, state, matrix, Arg("upper"), rhs)
       .define_module_function("lincgresults", &results<alglib::lincgresults, LinCGState, lincgreport>, state)
       .define_module_function("linlsqrcreate", &create_lsqr, Arg("rows"), Arg("columns"))
       .define_module_function("linlsqrcreatebuf", &resize_lsqr, Arg("rows"), Arg("columns"), state)
       .define_module_function("linlsqrsetprecunit", &configure<alglib::linlsqrsetprecunit, LinLSQRState>, state)
       .define_module_function("linlsqrsetprecdiag", &configure<alglib::linlsqrsetprecdiag, LinLSQRState>, state)
       .define_module_function("linlsqrsetlambdai", &configure<alglib::linlsqrsetlambdai, LinLSQRState, double>,
                               state, Arg("regularization"))
       .define_module_function("linlsqrsetcond", &configure<alglib::linlsqrsetcond, LinLSQRState, double, double, ae_int_t>,
                               state, Arg("eps_a"), Arg("eps_b"), limit)
       .define_module_function("linlsqrsetxrep", &configure<alglib::linlsqrsetxrep, LinLSQRState, bool>, state, enabled)
       .define_module_function("linlsqrsolvesparse", &solve_lsqr, state, matrix, rhs)
       .define_module_function("linlsqrresults", &results<alglib::linlsqrresults, LinLSQRState, linlsqrreport>, state)
       .define_module_function("linlsqrpeekiterationscount", &lsqr_iterations, state)
       .define_module_function("linlsqrrequesttermination", &request_lsqr_termination, state);
}
}
