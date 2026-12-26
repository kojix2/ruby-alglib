#include "bindings.hpp"
#include "linear_algebra/dense/matrix_blocks.hpp"
#include "linalg.h"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace matrix_blocks;

template <typename Matrix>
Matrix triangular(const Array &input, MatrixBlock block, bool upper, bool unit)
{
    auto matrix = read_triangle<Matrix>(input, block, upper, unit);
    if (!unit)
    {
        for (ae_int_t i = 0; i < block.rows; ++i)
        {
            if (ruby_number(matrix[i][i]) == 0.0)
            {
                throw std::invalid_argument("triangular matrix has a zero diagonal entry");
            }
        }
    }
    return matrix;
}

Array solve_vector(ae_int_t n, Array a, ae_int_t ia, ae_int_t ja, bool upper, bool unit, ae_int_t operation,
                   Array x, ae_int_t ix)
{
    check_operation<RealMatrix>(operation);
    Rice::detail::protect(rb_check_frozen, x.value());
    const auto matrix = triangular<RealMatrix>(a, MatrixBlock{n, n, ia, ja}, upper, unit);
    auto output = real_vector_slice(x, ix, n);
    alglib::rmatrixtrsv(n, matrix, 0, 0, upper, unit, operation, output, 0);
    return write_slice(x, output, ix);
}

template <typename Matrix, auto function, bool left>
Array solve_matrix(ae_int_t m, ae_int_t n, Array a, ae_int_t ia, ae_int_t ja, bool upper, bool unit, ae_int_t operation,
                   Array x, ae_int_t ix, ae_int_t jx)
{
    check_operation<Matrix>(operation);
    const MatrixBlock target{m, n, ix, jx};
    auto output = output_block<Matrix>(x, target, true);
    if (m == 0 || n == 0)
    {
        return x;
    }
    const auto order = left ? m : n;
    const auto matrix = triangular<Matrix>(a, MatrixBlock{order, order, ia, ja}, upper, unit);
    function(m, n, matrix, 0, 0, upper, unit, operation, output, 0, 0, alglib::xdefault);
    return write_block(x, output, target);
}
}

void bind_triangular_blocks(Module raw)
{
    const Arg m("m"), n("n"), a("a"), ia("ia"), ja("ja"), upper("upper"), unit("unit");
    const Arg op("operation"), x("x"), ix("ix"), jx("jx");
    raw.define_module_function("rmatrixtrsv", &solve_vector, n, a, ia, ja, upper, unit, op, x, ix)
       .define_module_function("rmatrixlefttrsm", &solve_matrix<RealMatrix, alglib::rmatrixlefttrsm, true>,
                               m, n, a, ia, ja, upper, unit, op, x, ix, jx)
       .define_module_function("rmatrixrighttrsm", &solve_matrix<RealMatrix, alglib::rmatrixrighttrsm, false>,
                               m, n, a, ia, ja, upper, unit, op, x, ix, jx)
       .define_module_function("cmatrixlefttrsm", &solve_matrix<ComplexMatrix, alglib::cmatrixlefttrsm, true>,
                               m, n, a, ia, ja, upper, unit, op, x, ix, jx)
       .define_module_function("cmatrixrighttrsm", &solve_matrix<ComplexMatrix, alglib::cmatrixrighttrsm, false>,
                               m, n, a, ia, ja, upper, unit, op, x, ix, jx);
}
}
