#include "bindings.hpp"
#include "linear_algebra/sparse/sparse_inputs.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::normestimatorstate;
using alglib::sparsematrix;

struct NormEstimatorState
{
    normestimatorstate native;
    ae_int_t rows;
    ae_int_t columns;
    bool estimated = false;

    NormEstimatorState(ae_int_t m, ae_int_t n, ae_int_t starts, ae_int_t iterations) : rows(m), columns(n)
    {
        alglib::normestimatorcreate(m, n, starts, iterations, native);
    }
};

NormEstimatorState create(ae_int_t rows, ae_int_t columns, ae_int_t starts, ae_int_t iterations)
{
    return NormEstimatorState(rows, columns, starts, iterations);
}

void set_seed(NormEstimatorState &state, ae_int_t seed)
{
    alglib::normestimatorsetseed(state.native, seed);
}

void estimate(NormEstimatorState &state, const sparsematrix &matrix)
{
    if (!alglib::sparseiscrs(matrix) || alglib::sparsegetnrows(matrix) != state.rows ||
        alglib::sparsegetncols(matrix) != state.columns)
    {
        throw std::invalid_argument("norm estimation requires a CRS matrix matching the estimator dimensions");
    }
    require_initialized_crs(matrix);
    state.estimated = false;
    alglib::normestimatorestimatesparse(state.native, matrix);
    state.estimated = true;
}

double results(const NormEstimatorState &state)
{
    if (!state.estimated)
    {
        throw std::runtime_error("norm results require a completed estimate");
    }
    double value;
    alglib::normestimatorresults(state.native, value);
    return value;
}
}

void bind_norm_estimator(Module raw)
{
    define_class_under<NormEstimatorState>(raw, "NormEstimatorState");
    const Arg state("state");
    raw.define_module_function("normestimatorcreate", &create, Arg("rows"), Arg("columns"),
                               Arg("starts") = ae_int_t{5}, Arg("iterations") = ae_int_t{5})
       .define_module_function("normestimatorsetseed", &set_seed, state, Arg("seed"))
       .define_module_function("normestimatorestimatesparse", &estimate, state, Arg("matrix"))
       .define_module_function("normestimatorresults", &results, state);
}
}
