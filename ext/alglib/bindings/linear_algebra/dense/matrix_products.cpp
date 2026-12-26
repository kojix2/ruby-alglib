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
Matrix operand(Array input, ae_int_t rows, ae_int_t columns, ae_int_t row, ae_int_t column, ae_int_t operation)
{
    const MatrixBlock block = operation == 0 ?
        MatrixBlock{rows, columns, row, column} : MatrixBlock{columns, rows, row, column};
    return read_block<Matrix>(input, block);
}

template <typename Matrix>
auto coefficient(Object value)
{
    Rice::detail::From_Ruby<double> number;
    if constexpr (std::is_same_v<Matrix, RealMatrix>)
    {
        return number.convert(value.value());
    }
    else
    {
        if (value.rb_type() == RUBY_T_COMPLEX)
        {
            return alglib::complex{number.convert(rb_complex_real(value.value())),
                                   number.convert(rb_complex_imag(value.value()))};
        }
        return alglib::complex{number.convert(value.value()), 0.0};
    }
}

template <typename Matrix, auto function>
Array gemm(ae_int_t m, ae_int_t n, ae_int_t k, Object alpha_input, Array a, ae_int_t ia, ae_int_t ja, ae_int_t opa,
           Array b, ae_int_t ib, ae_int_t jb, ae_int_t opb, Object beta_input, Array c, ae_int_t ic, ae_int_t jc)
{
    check_operation<Matrix>(opa);
    check_operation<Matrix>(opb);
    if (k < 0)
    {
        throw std::invalid_argument("inner dimension must be nonnegative");
    }
    const auto alpha = coefficient<Matrix>(alpha_input);
    const auto beta = coefficient<Matrix>(beta_input);
    const MatrixBlock block{m, n, ic, jc};
    auto output = output_block<Matrix>(c, block, ruby_number(beta) != 0.0);
    if (m == 0 || n == 0)
    {
        return c;
    }
    const bool active = k > 0 && ruby_number(alpha) != 0.0;
    const auto left = active ? operand<Matrix>(a, m, k, ia, ja, opa) : Matrix{};
    const auto right = active ? operand<Matrix>(b, k, n, ib, jb, opb) : Matrix{};
    function(m, n, k, alpha, left, 0, 0, opa, right, 0, 0, opb, beta, output, 0, 0, alglib::xdefault);
    return write_block(c, output, block);
}

template <typename Matrix, auto function>
Array multiply_vector(ae_int_t m, ae_int_t n, Array a, ae_int_t ia, ae_int_t ja, ae_int_t opa,
                      Array x, ae_int_t ix, Array y, ae_int_t iy)
{
    check_operation<Matrix>(opa);
    Rice::detail::protect(rb_check_frozen, y.value());
    check_slice_size(y, iy, m);
    const auto input = operand<Matrix>(a, m, n, ia, ja, opa);
    const auto vector = read_slice<Matrix>(x, ix, n);
    Vector<Matrix> result;
    result.setlength(m);
    function(m, n, input, 0, 0, opa, vector, 0, result, 0, alglib::xdefault);
    return write_slice(y, result, iy);
}

Array gemv(ae_int_t m, ae_int_t n, double alpha, Array a, ae_int_t ia, ae_int_t ja, ae_int_t opa,
           Array x, ae_int_t ix, double beta, Array y, ae_int_t iy)
{
    check_operation<RealMatrix>(opa);
    if (n < 0)
    {
        throw std::invalid_argument("inner dimension must be nonnegative");
    }
    Rice::detail::protect(rb_check_frozen, y.value());
    check_slice_size(y, iy, m);
    alglib::real_1d_array output;
    if (beta == 0.0)
    {
        output.setlength(m);
    }
    else
    {
        output = real_vector_slice(y, iy, m);
    }
    const bool active = m > 0 && n > 0 && alpha != 0.0;
    const auto input = active ? operand<RealMatrix>(a, m, n, ia, ja, opa) : RealMatrix{};
    const auto vector = active ? real_vector_slice(x, ix, n) : alglib::real_1d_array{};
    alglib::rmatrixgemv(m, n, alpha, input, 0, 0, opa, vector, 0, beta, output, 0);
    return write_slice(y, output, iy);
}

Array symmetric_vector(ae_int_t n, double alpha, Array a, ae_int_t ia, ae_int_t ja, bool upper,
                       Array x, ae_int_t ix, double beta, Array y, ae_int_t iy)
{
    Rice::detail::protect(rb_check_frozen, y.value());
    check_slice_size(y, iy, n);
    alglib::real_1d_array output;
    if (beta == 0.0)
    {
        output.setlength(n);
    }
    else
    {
        output = real_vector_slice(y, iy, n);
    }
    const bool active = n > 0 && alpha != 0.0;
    const auto input = active ? read_triangle<RealMatrix>(a, MatrixBlock{n, n, ia, ja}, upper) : RealMatrix{};
    const auto vector = active ? real_vector_slice(x, ix, n) : alglib::real_1d_array{};
    alglib::rmatrixsymv(n, alpha, input, 0, 0, upper, vector, 0, beta, output, 0);
    return write_slice(y, output, iy);
}

double quadratic_form(ae_int_t n, Array a, ae_int_t ia, ae_int_t ja, bool upper, Array x, ae_int_t ix,
                      std::optional<Array> workspace)
{
    const auto input = read_triangle<RealMatrix>(a, MatrixBlock{n, n, ia, ja}, upper);
    const auto vector = real_vector_slice(x, ix, n);
    if (workspace)
    {
        Rice::detail::protect(rb_check_frozen, workspace->value());
        check_slice_size(*workspace, 0, n);
    }
    alglib::real_1d_array temporary;
    temporary.setlength(n);
    const auto value = alglib::rmatrixsyvmv(n, input, 0, 0, upper, vector, 0, temporary);
    if (workspace)
    {
        write_slice(*workspace, temporary, 0);
    }
    return value;
}

template <typename Matrix, auto function>
Array rank_k(ae_int_t n, ae_int_t k, double alpha, Array a, ae_int_t ia, ae_int_t ja, ae_int_t opa,
             double beta, Array c, ae_int_t ic, ae_int_t jc, bool upper)
{
    const ae_int_t transpose = std::is_same_v<Matrix, RealMatrix> ? 1 : 2;
    if ((opa != 0 && opa != transpose) || k < 0)
    {
        throw std::invalid_argument("invalid rank-k operation or inner dimension");
    }
    Rice::detail::protect(rb_check_frozen, c.value());
    const MatrixBlock block{n, n, ic, jc};
    auto output = beta == 0.0 ? output_block<Matrix>(c, block, false) : read_triangle<Matrix>(c, block, upper);
    const bool active = n > 0 && k > 0 && alpha != 0.0;
    const auto input = active ? operand<Matrix>(a, n, k, ia, ja, opa) : Matrix{};
    function(n, k, alpha, input, 0, 0, opa, beta, output, 0, 0, upper, alglib::xdefault);
    return write_block(c, output, block, triangle(upper));
}
}

void bind_matrix_products(Module raw)
{
    const Arg m("m"), n("n"), k("k"), a("a"), ia("ia"), ja("ja"), opa("operation_a");
    const Arg b("b"), ib("ib"), jb("jb"), opb("operation_b"), c("c"), ic("ic"), jc("jc");
    const Arg x("x"), ix("ix"), y("y"), iy("iy"), alpha("alpha"), beta("beta"), upper("upper");
    raw.define_module_function("rmatrixgemm", &gemm<RealMatrix, alglib::rmatrixgemm>,
                               m, n, k, alpha, a, ia, ja, opa, b, ib, jb, opb, beta, c, ic, jc)
       .define_module_function("cmatrixgemm", &gemm<ComplexMatrix, alglib::cmatrixgemm>,
                               m, n, k, alpha, a, ia, ja, opa, b, ib, jb, opb, beta, c, ic, jc)
       .define_module_function("rmatrixmv", &multiply_vector<RealMatrix, alglib::rmatrixmv>,
                               m, n, a, ia, ja, opa, x, ix, y, iy)
       .define_module_function("cmatrixmv", &multiply_vector<ComplexMatrix, alglib::cmatrixmv>,
                               m, n, a, ia, ja, opa, x, ix, y, iy)
       .define_module_function("rmatrixgemv", &gemv, m, n, alpha, a, ia, ja, opa, x, ix, beta, y, iy)
       .define_module_function("rmatrixsymv", &symmetric_vector, n, alpha, a, ia, ja, upper, x, ix, beta, y, iy)
       .define_module_function("rmatrixsyvmv", &quadratic_form,
                               n, a, ia, ja, upper, x, ix, Arg("workspace") = std::optional<Array>{})
       .define_module_function("rmatrixsyrk", &rank_k<RealMatrix, alglib::rmatrixsyrk>,
                               n, k, alpha, a, ia, ja, opa, beta, c, ic, jc, upper)
       .define_module_function("cmatrixherk", &rank_k<ComplexMatrix, alglib::cmatrixherk>,
                               n, k, alpha, a, ia, ja, opa, beta, c, ic, jc, upper)
       .define_module_function("cmatrixsyrk", &rank_k<ComplexMatrix, alglib::cmatrixsyrk>,
                               n, k, alpha, a, ia, ja, opa, beta, c, ic, jc, upper);
}
}
