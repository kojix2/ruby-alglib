#include "bindings.hpp"
#include "linear_algebra/dense/dense_inputs.hpp"
#include "linalg.h"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace dense_inputs;

template <typename Matrix, typename... Flags>
using Estimate = double (*)(const Matrix &, ae_int_t, Flags..., alglib::xparams);

template <typename Matrix, Estimate<Matrix> function>
double estimate(Array input, Length n)
{
    const auto matrix = read_system<Matrix>(input, n);
    return function(matrix, matrix.rows(), alglib::xdefault);
}

template <typename Matrix, Estimate<Matrix, bool> function>
double positive(Array input, bool upper, Length n)
{
    const auto matrix = read_system<Matrix>(input, n);
    return function(matrix, matrix.rows(), upper, alglib::xdefault);
}

template <typename Matrix, bool (*cholesky)(Matrix &, ae_int_t, bool, alglib::xparams),
          Estimate<Matrix, bool> function>
double positive_from_matrix(Array input, bool upper, Length n)
{
    auto matrix = read_system<Matrix>(input, n);
    const auto order = matrix.rows();
    if (!cholesky(matrix, order, upper, alglib::xdefault))
    {
        return -1.0;
    }
    // In 4.08 the non-factor rcond entry points mis-scale the original norm.
    // The factor-based estimators compute the norm from the factor itself.
    return function(matrix, order, upper, alglib::xdefault);
}

template <typename Matrix, Estimate<Matrix, bool, bool> function>
double triangular(Array input, bool upper, bool unit, Length n)
{
    const auto matrix = read_system<Matrix>(input, n);
    return function(matrix, matrix.rows(), upper, unit, alglib::xdefault);
}

double rectangular(Array input, Length rows, Length columns)
{
    const auto matrix = real_matrix(input);
    const auto m = dimension(rows, matrix.rows());
    const auto n = dimension(columns, matrix.cols());
    return alglib::rmatrixrcond2rect(matrix, m, n);
}
}

void bind_condition_numbers(Module raw)
{
    const Arg matrix("matrix"), factor("factor"), upper("upper"), unit("unit");
    const auto n = Arg("n") = Length{};
    raw.define_module_function("rmatrixrcond1", &estimate<RealMatrix, alglib::rmatrixrcond1>, matrix, n)
       .define_module_function("rmatrixrcond2", &estimate<RealMatrix, alglib::rmatrixrcond2>, matrix, n)
       .define_module_function("rmatrixrcond2rect", &rectangular, matrix, Arg("rows") = Length{}, Arg("columns") = Length{})
       .define_module_function("rmatrixrcondinf", &estimate<RealMatrix, alglib::rmatrixrcondinf>, matrix, n)
       .define_module_function("cmatrixrcond1", &estimate<ComplexMatrix, alglib::cmatrixrcond1>, matrix, n)
       .define_module_function("cmatrixrcondinf", &estimate<ComplexMatrix, alglib::cmatrixrcondinf>, matrix, n)
       .define_module_function("rmatrixlurcond1", &estimate<RealMatrix, alglib::rmatrixlurcond1>, factor, n)
       .define_module_function("rmatrixlurcondinf", &estimate<RealMatrix, alglib::rmatrixlurcondinf>, factor, n)
       .define_module_function("cmatrixlurcond1", &estimate<ComplexMatrix, alglib::cmatrixlurcond1>, factor, n)
       .define_module_function("cmatrixlurcondinf", &estimate<ComplexMatrix, alglib::cmatrixlurcondinf>, factor, n)
       .define_module_function("spdmatrixrcond",
                               &positive_from_matrix<RealMatrix, alglib::spdmatrixcholesky, alglib::spdmatrixcholeskyrcond>,
                               matrix, upper, n)
       .define_module_function("spdmatrixrcond2", &positive<RealMatrix, alglib::spdmatrixrcond2>, matrix, upper, n)
       .define_module_function("hpdmatrixrcond",
                               &positive_from_matrix<ComplexMatrix, alglib::hpdmatrixcholesky, alglib::hpdmatrixcholeskyrcond>,
                               matrix, upper, n)
       .define_module_function("spdmatrixcholeskyrcond", &positive<RealMatrix, alglib::spdmatrixcholeskyrcond>, factor, upper, n)
       .define_module_function("hpdmatrixcholeskyrcond", &positive<ComplexMatrix, alglib::hpdmatrixcholeskyrcond>, factor, upper, n)
       .define_module_function("rmatrixtrrcond1", &triangular<RealMatrix, alglib::rmatrixtrrcond1>, matrix, upper, unit, n)
       .define_module_function("rmatrixtrrcond2", &triangular<RealMatrix, alglib::rmatrixtrrcond2>, matrix, upper, unit, n)
       .define_module_function("rmatrixtrrcondinf", &triangular<RealMatrix, alglib::rmatrixtrrcondinf>, matrix, upper, unit, n)
       .define_module_function("cmatrixtrrcond1", &triangular<ComplexMatrix, alglib::cmatrixtrrcond1>, matrix, upper, unit, n)
       .define_module_function("cmatrixtrrcondinf", &triangular<ComplexMatrix, alglib::cmatrixtrrcondinf>, matrix, upper, unit, n);
}
}
