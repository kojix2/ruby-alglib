#include "bindings.hpp"
#include "linear_algebra/dense/dense_inputs.hpp"
#include "linalg.h"
#include <cmath>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace dense_inputs;

template <typename Matrix, auto function>
Array orthogonal(ae_int_t order)
{
    if (order < 1)
    {
        throw std::invalid_argument("matrix order must be positive");
    }
    Matrix matrix;
    function(order, matrix, alglib::xdefault);
    return to_ruby(matrix);
}

template <typename Matrix, auto function>
Array conditioned(ae_int_t order, double condition)
{
    if (order < 1 || condition < 1.0 || !std::isfinite(condition))
    {
        throw std::invalid_argument("expected a positive matrix order and a finite condition number of at least one");
    }
    Matrix matrix;
    function(order, condition, matrix, alglib::xdefault);
    return to_ruby(matrix);
}

template <typename Matrix, auto function>
void multiply(Array input, Length rows, Length columns)
{
    Rice::detail::protect(rb_check_frozen, input.value());
    auto matrix = read_matrix<Matrix>(input);
    const auto m = dimension(rows, matrix.rows());
    const auto n = dimension(columns, matrix.cols());
    function(matrix, m, n, alglib::xdefault);
    replace_region(input, matrix, m, n);
}

template <typename Matrix, auto function>
void similarity(Array input, Length size)
{
    Rice::detail::protect(rb_check_frozen, input.value());
    auto matrix = read_matrix<Matrix>(input);
    const auto n = square_dimension(matrix, size);
    function(matrix, n, alglib::xdefault);
    if constexpr (std::is_same_v<Matrix, ComplexMatrix>)
    {
        // Hermitian eigensolvers require the diagonal to be exactly real.
        for (ae_int_t i = 0; i < n; ++i)
        {
            matrix[i][i].y = 0.0;
        }
    }
    replace_region(input, matrix, n, n);
}
}

void bind_matrix_generators(Module raw)
{
    const Arg order("n"), condition("condition"), matrix("matrix");
    const auto rows = Arg("rows") = Length{};
    const auto columns = Arg("columns") = Length{};
    const auto n = Arg("n") = Length{};
    raw.define_module_function("rmatrixrndorthogonal", &orthogonal<RealMatrix, alglib::rmatrixrndorthogonal>, order)
       .define_module_function("cmatrixrndorthogonal", &orthogonal<ComplexMatrix, alglib::cmatrixrndorthogonal>, order)
       .define_module_function("rmatrixrndcond", &conditioned<RealMatrix, alglib::rmatrixrndcond>, order, condition)
       .define_module_function("cmatrixrndcond", &conditioned<ComplexMatrix, alglib::cmatrixrndcond>, order, condition)
       .define_module_function("smatrixrndcond", &conditioned<RealMatrix, alglib::smatrixrndcond>, order, condition)
       .define_module_function("hmatrixrndcond", &conditioned<ComplexMatrix, alglib::hmatrixrndcond>, order, condition)
       .define_module_function("spdmatrixrndcond", &conditioned<RealMatrix, alglib::spdmatrixrndcond>, order, condition)
       .define_module_function("hpdmatrixrndcond", &conditioned<ComplexMatrix, alglib::hpdmatrixrndcond>, order, condition)
       .define_module_function("rmatrixrndorthogonalfromtheright", &multiply<RealMatrix, alglib::rmatrixrndorthogonalfromtheright>,
                               matrix, rows, columns)
       .define_module_function("rmatrixrndorthogonalfromtheleft", &multiply<RealMatrix, alglib::rmatrixrndorthogonalfromtheleft>,
                               matrix, rows, columns)
       .define_module_function("cmatrixrndorthogonalfromtheright", &multiply<ComplexMatrix, alglib::cmatrixrndorthogonalfromtheright>,
                               matrix, rows, columns)
       .define_module_function("cmatrixrndorthogonalfromtheleft", &multiply<ComplexMatrix, alglib::cmatrixrndorthogonalfromtheleft>,
                               matrix, rows, columns)
       .define_module_function("smatrixrndmultiply", &similarity<RealMatrix, alglib::smatrixrndmultiply>, matrix, n)
       .define_module_function("hmatrixrndmultiply", &similarity<ComplexMatrix, alglib::hmatrixrndmultiply>, matrix, n);
}
}
