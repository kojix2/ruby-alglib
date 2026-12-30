#include "bindings.hpp"
#include "support/array_input.hpp"
#include "linear_algebra/dense/dense_inputs.hpp"
#include "support/native_worker.hpp"
#include "support/numerical_results.hpp"
#include "linalg.h"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace dense_inputs;

Array singular_values(Object input, ae_int_t left, ae_int_t right, ae_int_t workspace, Length rows, Length columns)
{
    if (left < 0 || left > 2 || right < 0 || right > 2 || workspace < 0 || workspace > 2)
    {
        throw std::invalid_argument("singular vector and workspace modes must be 0, 1, or 2");
    }
    const auto matrix = input_matrix(input);
    const auto m = dimension(rows, matrix.rows(), 0);
    const auto n = dimension(columns, matrix.cols(), 0);
    alglib::real_1d_array values;
    RealMatrix u, vt;
    bool converged = false;
    without_gvl([&] { converged = alglib::rmatrixsvd(matrix, m, n, left, right, workspace, values, u, vt); });
    const bool success = converged && finite_vector(values) && finite_matrix(u) && finite_matrix(vt);
    Array result;
    result.push(success);
    if (success)
    {
        result.push(to_ruby(values));
        result.push(to_ruby(u));
        result.push(to_ruby(vt));
    }
    else
    {
        result.push(Object(Qnil));
        result.push(Object(Qnil));
        result.push(Object(Qnil));
    }
    return result;
}
}

void bind_singular_values(Module raw)
{
    raw.define_module_function("rmatrixsvd", &singular_values, Arg("matrix"),
                               Arg("left") = ae_int_t{1}, Arg("right") = ae_int_t{1}, Arg("workspace") = ae_int_t{2},
                               Arg("rows") = Length{}, Arg("columns") = Length{});
}
}
