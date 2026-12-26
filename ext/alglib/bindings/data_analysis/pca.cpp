#include "bindings.hpp"
#include "support/arrays.hpp"
#include "dataanalysis.h"
#include <optional>

namespace ruby_alglib
{
using namespace Rice;
namespace
{
using alglib::ae_int_t;
using Length = std::optional<ae_int_t>;

Hash build_basis(Array observations, Length rows, Length columns)
{
    const auto data = real_matrix(observations);
    const ae_int_t n = rows.value_or(data.rows());
    const ae_int_t m = columns.value_or(data.cols());
    if (n < 0 || m < 0 || n > data.rows() || m > data.cols())
    {
        throw std::invalid_argument("requested PCA dimensions exceed the input size");
    }

    alglib::real_1d_array variances;
    alglib::real_2d_array basis;
    alglib::pcabuildbasis(data, n, m, variances, basis);

    Hash result;
    result["s2"] = to_ruby(variances);
    result["v"] = to_ruby(basis);
    return result;
}
}

void bind_pca(Module raw)
{
    raw.define_module_function("pcabuildbasis", &build_basis, Arg("observations"),
                               Arg("rows") = Length{}, Arg("columns") = Length{});
}
}
