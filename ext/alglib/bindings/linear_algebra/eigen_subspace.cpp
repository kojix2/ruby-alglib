#include "bindings.hpp"
#include "linear_algebra/dense/matrix_blocks.hpp"
#include "linear_algebra/sparse/sparse_inputs.hpp"
#include "linalg.h"
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace matrix_blocks;
using alglib::eigsubspacereport;
using alglib::eigsubspacestate;
using alglib::real_1d_array;
using alglib::sparsematrix;

struct EigenSubspaceState
{
    enum class Phase { Idle, Ready, Request, Complete, Failed };

    eigsubspacestate native;
    ae_int_t order = 0;
    Phase phase = Phase::Idle;

    void require_available() const
    {
        if (phase == Phase::Failed)
        {
            throw std::runtime_error("reinitialize the eigensolver after a failed out-of-core iteration");
        }
        if (phase == Phase::Ready || phase == Phase::Request)
        {
            throw std::runtime_error("the subspace eigensolver is active");
        }
    }

    void require_request() const
    {
        if (phase != Phase::Request)
        {
            throw std::runtime_error("the subspace eigensolver has no outstanding request");
        }
    }
};

void check_dimensions(ae_int_t order, ae_int_t count)
{
    if (order <= 0 || count <= 0 || count > order || count > std::numeric_limits<ae_int_t>::max() / 2)
    {
        throw std::invalid_argument("expected a positive matrix order and a count within that order");
    }
    const auto workspace_columns = std::min(std::max<ae_int_t>(2 * count, 8), order);
    if (order > std::numeric_limits<ae_int_t>::max() / workspace_columns)
    {
        throw std::invalid_argument("subspace workspace dimensions are too large");
    }
}

EigenSubspaceState create(ae_int_t order, ae_int_t count)
{
    check_dimensions(order, count);
    EigenSubspaceState state;
    alglib::eigsubspacecreate(order, count, state.native);
    state.order = order;
    return state;
}

void resize(ae_int_t order, ae_int_t count, EigenSubspaceState &state)
{
    check_dimensions(order, count);
    alglib::eigsubspacecreatebuf(order, count, state.native);
    state.order = order;
    state.phase = EigenSubspaceState::Phase::Idle;
}

template <auto function, typename... Args>
void configure(EigenSubspaceState &state, Args... args)
{
    state.require_available();
    function(state.native, args..., alglib::xdefault);
}

Array result(const real_1d_array &values, const RealMatrix &vectors, eigsubspacereport &&report)
{
    Array output;
    output.push(to_ruby(values));
    output.push(to_ruby(vectors));
    output.push(std::move(report), true);
    return output;
}

void start(EigenSubspaceState &state, ae_int_t mode)
{
    state.require_available();
    alglib::eigsubspaceoocstart(state.native, mode);
    state.phase = EigenSubspaceState::Phase::Ready;
}

bool advance(EigenSubspaceState &state)
{
    using Phase = EigenSubspaceState::Phase;
    if (state.phase == Phase::Request)
    {
        throw std::runtime_error("the outstanding matrix product request needs a reply");
    }
    if (state.phase != Phase::Ready)
    {
        throw std::runtime_error("start the out-of-core eigensolver before advancing it");
    }
    state.phase = Phase::Failed;
    const bool waiting = alglib::eigsubspaceooccontinue(state.native);
    state.phase = waiting ? Phase::Request : Phase::Complete;
    return waiting;
}

Array request_info(EigenSubspaceState &state)
{
    state.require_request();
    ae_int_t type, columns;
    alglib::eigsubspaceoocgetrequestinfo(state.native, type, columns);
    Array result;
    result.push(type);
    result.push(columns);
    return result;
}

Array request_data(EigenSubspaceState &state)
{
    state.require_request();
    RealMatrix input;
    alglib::eigsubspaceoocgetrequestdata(state.native, input);
    return to_ruby(input);
}

void send_product(EigenSubspaceState &state, Array input)
{
    ae_int_t type, columns;
    state.require_request();
    alglib::eigsubspaceoocgetrequestinfo(state.native, type, columns);
    if (type != 0)
    {
        throw std::runtime_error("unsupported subspace eigenvalue request");
    }
    const auto values = real_matrix(input, state.order, columns);
    state.require_request();
    alglib::eigsubspaceoocgetrequestinfo(state.native, type, columns);
    if (type != 0 || values.rows() != state.order || values.cols() != columns)
    {
        throw std::invalid_argument("product dimensions must match the outstanding subspace request");
    }
    alglib::eigsubspaceoocsendresult(state.native, values);
    state.phase = EigenSubspaceState::Phase::Ready;
}

Array stop(EigenSubspaceState &state)
{
    if (state.phase != EigenSubspaceState::Phase::Complete)
    {
        throw std::runtime_error("results require a completed out-of-core eigensolver");
    }
    real_1d_array values;
    RealMatrix vectors;
    eigsubspacereport report;
    alglib::eigsubspaceoocstop(state.native, values, vectors, report);
    return result(values, vectors, std::move(report));
}

Array solve_dense(EigenSubspaceState &state, Array input, bool upper)
{
    const auto matrix = read_triangle<RealMatrix>(input, MatrixBlock{state.order, state.order, 0, 0}, upper);
    state.require_available();
    if (matrix.rows() != state.order)
    {
        throw std::invalid_argument("matrix dimensions must match the eigensolver");
    }
    state.phase = EigenSubspaceState::Phase::Idle;
    real_1d_array values;
    RealMatrix vectors;
    eigsubspacereport report;
    alglib::eigsubspacesolvedenses(state.native, matrix, upper, values, vectors, report);
    return result(values, vectors, std::move(report));
}

Array solve_sparse(EigenSubspaceState &state, const sparsematrix &matrix, bool upper)
{
    state.require_available();
    if (alglib::sparsegetnrows(matrix) != state.order || alglib::sparsegetncols(matrix) != state.order)
    {
        throw std::invalid_argument("sparse matrix dimensions must match the eigensolver");
    }
    require_initialized_crs(matrix);
    state.phase = EigenSubspaceState::Phase::Idle;
    real_1d_array values;
    RealMatrix vectors;
    eigsubspacereport report;
    alglib::eigsubspacesolvesparses(state.native, matrix, upper, values, vectors, report);
    return result(values, vectors, std::move(report));
}
}

void bind_eigen_subspace(Module raw)
{
    define_class_under<EigenSubspaceState>(raw, "EigenSubspaceState");
    define_class_under<eigsubspacereport>(raw, "EigenSubspaceReport")
        .define_method("iterationscount", [](const eigsubspacereport &report) { return report.iterationscount; });

    const Arg state("state"), n("n"), k("k"), matrix("matrix"), upper("upper");
    raw.define_module_function("eigsubspacecreate", &create, n, k)
       .define_module_function("eigsubspacecreatebuf", &resize, n, k, state)
       .define_module_function("eigsubspacesetcond", &configure<alglib::eigsubspacesetcond, double, ae_int_t>,
                               state, Arg("eps"), Arg("max_iterations") = ae_int_t{0})
       .define_module_function("eigsubspacesetwarmstart", &configure<alglib::eigsubspacesetwarmstart, bool>,
                               state, Arg("warm_start"))
       .define_module_function("eigsubspaceoocstart", &start, state, Arg("mode") = ae_int_t{0})
       .define_module_function("eigsubspaceooccontinue", &advance, state)
       .define_module_function("eigsubspaceoocgetrequestinfo", &request_info, state)
       .define_module_function("eigsubspaceoocgetrequestdata", &request_data, state)
       .define_module_function("eigsubspaceoocsendresult", &send_product, state, Arg("product"))
       .define_module_function("eigsubspaceoocstop", &stop, state)
       .define_module_function("eigsubspacesolvedenses", &solve_dense, state, matrix, upper)
       .define_module_function("eigsubspacesolvesparses", &solve_sparse, state, matrix, upper);
}
}
