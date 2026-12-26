#include "bindings.hpp"
#include "linear_algebra/sparse/sparse_inputs.hpp"
#include "linear_algebra/sparse/sparse_solution.hpp"
#include <cmath>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::sparsematrix;
using alglib::sparsesolverreport;
using alglib::sparsesolverstate;

struct SparseSolverState
{
    enum class Phase { Idle, Advance, Product, Progress, Finished };

    sparsesolverstate native;
    ae_int_t order;
    Phase phase = Phase::Idle;

    explicit SparseSolverState(ae_int_t n) : order(n)
    {
        alglib::sparsesolvercreate(n, native);
    }

    void require_available() const
    {
        if (phase != Phase::Idle && phase != Phase::Finished)
        {
            throw std::runtime_error("out-of-core solver is active");
        }
    }

    void require_request() const
    {
        if (phase != Phase::Product && phase != Phase::Progress)
        {
            throw std::runtime_error("solver has no outstanding request");
        }
    }
};

Array gmres(const sparsematrix &matrix, Array rhs, ae_int_t k, double eps, ae_int_t max_iterations)
{
    require_initialized_crs(matrix);
    const auto b = real_vector(rhs, alglib::sparsegetnrows(matrix));
    real_1d_array values;
    sparsesolverreport report;
    alglib::sparsesolvegmres(matrix, b, k, eps, max_iterations, values, report);
    return sparse_solution(values, std::move(report));
}

Array symmetric_gmres(const sparsematrix &matrix, bool upper, Array rhs, ae_int_t k, double eps,
                      ae_int_t max_iterations)
{
    require_initialized_crs(matrix);
    const auto b = real_vector(rhs, alglib::sparsegetnrows(matrix));
    real_1d_array values;
    sparsesolverreport report;
    alglib::sparsesolvesymmetricgmres(matrix, upper, b, k, eps, max_iterations, values, report);
    return sparse_solution(values, std::move(report));
}

SparseSolverState create(ae_int_t order)
{
    return SparseSolverState(order);
}

template <auto function, typename... Args>
void configure(SparseSolverState &state, Args... args)
{
    state.require_available();
    function(state.native, args..., alglib::xdefault);
}

void starting_point(SparseSolverState &state, Array input)
{
    const auto values = real_vector(input, state.order);
    state.require_available();
    alglib::sparsesolversetstartingpoint(state.native, values);
}

template <auto function, typename... Args>
void solve(SparseSolverState &state, const sparsematrix &matrix, Args... args, Array rhs)
{
    require_initialized_crs(matrix);
    const auto b = real_vector(rhs, state.order);
    state.require_available();
    state.phase = SparseSolverState::Phase::Idle;
    function(state.native, matrix, args..., b, alglib::xdefault);
    state.phase = SparseSolverState::Phase::Finished;
}

template <void (*function)(sparsesolverstate &, real_1d_array &, sparsesolverreport &, alglib::xparams)>
Array results(SparseSolverState &state)
{
    if (state.phase != SparseSolverState::Phase::Finished)
    {
        throw std::runtime_error("results require a completed sparse solve");
    }
    real_1d_array values;
    sparsesolverreport report;
    function(state.native, values, report, alglib::xdefault);
    return sparse_solution(values, std::move(report));
}

void out_of_core_start(SparseSolverState &state, Array rhs)
{
    const auto b = real_vector(rhs, state.order);
    state.require_available();
    for (ae_int_t i = 0; i < b.length(); ++i)
    {
        if (!std::isfinite(b[i]))
        {
            throw std::invalid_argument("right-hand side must contain finite values");
        }
    }
    alglib::sparsesolveroocstart(state.native, b);
    state.phase = SparseSolverState::Phase::Advance;
}

bool out_of_core_continue(SparseSolverState &state)
{
    using Phase = SparseSolverState::Phase;
    if (state.phase == Phase::Product)
    {
        throw std::runtime_error("the outstanding matrix-vector request needs a reply");
    }
    if (state.phase != Phase::Advance && state.phase != Phase::Progress)
    {
        throw std::runtime_error("start the out-of-core solver before advancing it");
    }
    // A new run may replace this one if a native step raises.
    state.phase = Phase::Idle;
    if (!alglib::sparsesolverooccontinue(state.native))
    {
        state.phase = Phase::Finished;
        return false;
    }
    ae_int_t type;
    alglib::sparsesolveroocgetrequestinfo(state.native, type);
    if (type == 0 || type == -1)
    {
        state.phase = type == 0 ? Phase::Product : Phase::Progress;
        return true;
    }
    throw std::runtime_error("unsupported sparse solver request type");
}

ae_int_t request_info(const SparseSolverState &state)
{
    state.require_request();
    return state.phase == SparseSolverState::Phase::Product ? 0 : -1;
}

Array request_vector(SparseSolverState &state)
{
    state.require_request();
    real_1d_array input;
    alglib::sparsesolveroocgetrequestdata(state.native, input);
    return to_ruby(input);
}

double request_residual(SparseSolverState &state)
{
    if (state.phase != SparseSolverState::Phase::Progress)
    {
        throw std::runtime_error("a progress report is required to read the squared residual");
    }
    double residual;
    alglib::sparsesolveroocgetrequestdata1(state.native, residual);
    return residual;
}

void send_product(SparseSolverState &state, Array input)
{
    const auto product = real_vector(input, state.order);
    if (state.phase != SparseSolverState::Phase::Product)
    {
        throw std::runtime_error("solver has no outstanding matrix-vector request");
    }
    alglib::sparsesolveroocsendresult(state.native, product);
    state.phase = SparseSolverState::Phase::Advance;
}

void request_termination(SparseSolverState &state)
{
    alglib::sparsesolverrequesttermination(state.native);
}
}

void bind_sparse_iterative_solvers(Module raw)
{
    define_class_under<SparseSolverState>(raw, "SparseSolverState");
    const Arg matrix("matrix"), state("state"), rhs("rhs"), upper("upper");
    const auto k = Arg("k") = ae_int_t{0};
    const auto eps = Arg("eps") = 0.0;
    const auto max_iterations = Arg("max_iterations") = ae_int_t{0};
    raw.define_module_function("sparsesolvegmres", &gmres, matrix, rhs, k, eps, max_iterations)
       .define_module_function("sparsesolvesymmetricgmres", &symmetric_gmres,
                               matrix, upper, rhs, k, eps, max_iterations)
       .define_module_function("sparsesolvercreate", &create, Arg("n"))
       .define_module_function("sparsesolversetalgogmres", &configure<alglib::sparsesolversetalgogmres, ae_int_t>,
                               state, k)
       .define_module_function("sparsesolversetstartingpoint", &starting_point, state, Arg("starting_point"))
       .define_module_function("sparsesolversetcond", &configure<alglib::sparsesolversetcond, double, ae_int_t>,
                               state, eps, max_iterations)
       .define_module_function("sparsesolversetxrep", &configure<alglib::sparsesolversetxrep, bool>,
                               state, Arg("enabled"))
       .define_module_function("sparsesolversolve", &solve<alglib::sparsesolversolve>, state, matrix, rhs)
       .define_module_function("sparsesolversolvesymmetric", &solve<alglib::sparsesolversolvesymmetric, bool>,
                               state, matrix, upper, rhs)
       .define_module_function("sparsesolverresults", &results<alglib::sparsesolverresults>, state)
       .define_module_function("sparsesolveroocstart", &out_of_core_start, state, rhs)
       .define_module_function("sparsesolverooccontinue", &out_of_core_continue, state)
       .define_module_function("sparsesolveroocgetrequestinfo", &request_info, state)
       .define_module_function("sparsesolveroocgetrequestdata", &request_vector, state)
       .define_module_function("sparsesolveroocgetrequestdata1", &request_residual, state)
       .define_module_function("sparsesolveroocsendresult", &send_product, state, Arg("product"))
       .define_module_function("sparsesolveroocstop", &results<alglib::sparsesolveroocstop>, state)
       .define_module_function("sparsesolverrequesttermination", &request_termination, state);
}
}
