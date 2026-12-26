#include "bindings.hpp"
#include "linear_algebra/dense/dense_inputs.hpp"
#include "linalg.h"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace dense_inputs;
using alglib::real_1d_array;

template <typename Matrix>
using Reflectors = std::conditional_t<std::is_same_v<Matrix, RealMatrix>,
                                      real_1d_array, alglib::complex_1d_array>;

template <typename Matrix>
Reflectors<Matrix> read_reflectors(const Array &values, ae_int_t count)
{
    if constexpr (std::is_same_v<Matrix, RealMatrix>)
    {
        return real_vector(values, count);
    }
    else
    {
        return complex_vector(values, count);
    }
}

template <typename Matrix, auto function>
Array factor(Array input, Length rows, Length columns)
{
    Rice::detail::protect(rb_check_frozen, input.value());
    auto matrix = read_matrix<Matrix>(input);
    const auto m = dimension(rows, matrix.rows(), 0);
    const auto n = dimension(columns, matrix.cols(), 0);
    Reflectors<Matrix> tau;
    function(matrix, m, n, tau, alglib::xdefault);
    if (m > 0 && n > 0)
    {
        replace_region(input, matrix, m, n);
    }
    return to_ruby(tau);
}

template <typename Matrix, auto function, bool qr>
Array unpack_orthogonal(Array input, Array reflectors, Length vectors, Length rows, Length columns)
{
    const auto matrix = read_matrix<Matrix>(input);
    const auto m = dimension(rows, matrix.rows(), 0);
    const auto n = dimension(columns, matrix.cols(), 0);
    const auto count = dimension(vectors, qr ? m : n, 0);
    const auto tau = read_reflectors<Matrix>(reflectors, std::min(m, n));
    Matrix output;
    function(matrix, m, n, tau, count, output, alglib::xdefault);
    return to_ruby(output);
}

template <typename Matrix, auto function>
Array unpack_triangular(Array input, Length rows, Length columns)
{
    const auto matrix = read_matrix<Matrix>(input);
    const auto m = dimension(rows, matrix.rows(), 0);
    const auto n = dimension(columns, matrix.cols(), 0);
    Matrix output;
    function(matrix, m, n, output, alglib::xdefault);
    return to_ruby(output);
}

Array hessenberg(Array input, Length n)
{
    Rice::detail::protect(rb_check_frozen, input.value());
    auto matrix = read_matrix<RealMatrix>(input);
    const auto order = square_dimension(matrix, n, 0);
    real_1d_array tau;
    alglib::rmatrixhessenberg(matrix, order, tau);
    if (order > 0)
    {
        replace_region(input, matrix, order, order);
    }
    return to_ruby(tau);
}

Array hessenberg_q(Array input, Array reflectors, Length n)
{
    const auto matrix = read_matrix<RealMatrix>(input);
    const auto order = square_dimension(matrix, n, 0);
    const auto tau = real_vector(reflectors, std::max<ae_int_t>(0, order - 1));
    RealMatrix output;
    alglib::rmatrixhessenbergunpackq(matrix, order, tau, output);
    return to_ruby(output);
}

Array hessenberg_h(Array input, Length n)
{
    const auto matrix = read_matrix<RealMatrix>(input);
    const auto order = square_dimension(matrix, n, 0);
    RealMatrix output;
    alglib::rmatrixhessenbergunpackh(matrix, order, output);
    return to_ruby(output);
}

template <typename Matrix, auto function>
Array reduce_tridiagonal(Array input, bool upper, Length n)
{
    Rice::detail::protect(rb_check_frozen, input.value());
    auto matrix = read_matrix<Matrix>(input);
    const auto order = square_dimension(matrix, n, 0);
    Reflectors<Matrix> tau;
    real_1d_array diagonal, off_diagonal;
    function(matrix, order, upper, tau, diagonal, off_diagonal, alglib::xdefault);
    if (order > 0)
    {
        replace_region(input, matrix, order, order, triangle(upper));
    }
    Array result;
    result.push(to_ruby(tau));
    result.push(to_ruby(diagonal));
    result.push(to_ruby(off_diagonal));
    return result;
}

template <typename Matrix, auto function>
Array unpack_tridiagonal_q(Array input, bool upper, Array reflectors, Length n)
{
    const auto matrix = read_matrix<Matrix>(input);
    const auto order = square_dimension(matrix, n, 0);
    const auto tau = read_reflectors<Matrix>(reflectors, std::max<ae_int_t>(0, order - 1));
    Matrix q;
    function(matrix, order, upper, tau, q, alglib::xdefault);
    return to_ruby(q);
}

Array schur(Array input, Length n)
{
    Rice::detail::protect(rb_check_frozen, input.value());
    auto matrix = read_matrix<RealMatrix>(input);
    const auto order = square_dimension(matrix, n, 0);
    RealMatrix output;
    const bool success = alglib::rmatrixschur(matrix, order, output);
    Array result;
    result.push(success);
    if (success)
    {
        if (order > 0)
        {
            replace_region(input, matrix, order, order);
        }
        result.push(to_ruby(output));
    }
    else
    {
        result.push(Object(Qnil));
    }
    return result;
}
}

void bind_orthogonal_reductions(Module raw)
{
    const Arg a("matrix"), tau("reflectors");
    const auto rows = Arg("rows") = Length{};
    const auto columns = Arg("columns") = Length{};
    const auto qcols = Arg("q_columns") = Length{};
    const auto qrows = Arg("q_rows") = Length{};
    const auto n = Arg("n") = Length{};
    const Arg upper("upper");
    raw.define_module_function("rmatrixqr", &factor<RealMatrix, alglib::rmatrixqr>, a, rows, columns)
       .define_module_function("rmatrixlq", &factor<RealMatrix, alglib::rmatrixlq>, a, rows, columns)
       .define_module_function("cmatrixqr", &factor<ComplexMatrix, alglib::cmatrixqr>, a, rows, columns)
       .define_module_function("cmatrixlq", &factor<ComplexMatrix, alglib::cmatrixlq>, a, rows, columns)
       .define_module_function("rmatrixqrunpackq", &unpack_orthogonal<RealMatrix, alglib::rmatrixqrunpackq, true>,
                               a, tau, qcols, rows, columns)
       .define_module_function("rmatrixlqunpackq", &unpack_orthogonal<RealMatrix, alglib::rmatrixlqunpackq, false>,
                               a, tau, qrows, rows, columns)
       .define_module_function("cmatrixqrunpackq", &unpack_orthogonal<ComplexMatrix, alglib::cmatrixqrunpackq, true>,
                               a, tau, qcols, rows, columns)
       .define_module_function("cmatrixlqunpackq", &unpack_orthogonal<ComplexMatrix, alglib::cmatrixlqunpackq, false>,
                               a, tau, qrows, rows, columns)
       .define_module_function("rmatrixqrunpackr", &unpack_triangular<RealMatrix, alglib::rmatrixqrunpackr>, a, rows, columns)
       .define_module_function("rmatrixlqunpackl", &unpack_triangular<RealMatrix, alglib::rmatrixlqunpackl>, a, rows, columns)
       .define_module_function("cmatrixqrunpackr", &unpack_triangular<ComplexMatrix, alglib::cmatrixqrunpackr>, a, rows, columns)
       .define_module_function("cmatrixlqunpackl", &unpack_triangular<ComplexMatrix, alglib::cmatrixlqunpackl>, a, rows, columns)
       .define_module_function("rmatrixhessenberg", &hessenberg, a, n)
       .define_module_function("rmatrixhessenbergunpackq", &hessenberg_q, a, tau, n)
       .define_module_function("rmatrixhessenbergunpackh", &hessenberg_h, a, n)
       .define_module_function("smatrixtd", &reduce_tridiagonal<RealMatrix, alglib::smatrixtd>, a, upper, n)
       .define_module_function("hmatrixtd", &reduce_tridiagonal<ComplexMatrix, alglib::hmatrixtd>, a, upper, n)
       .define_module_function("smatrixtdunpackq", &unpack_tridiagonal_q<RealMatrix, alglib::smatrixtdunpackq>, a, upper, tau, n)
       .define_module_function("hmatrixtdunpackq", &unpack_tridiagonal_q<ComplexMatrix, alglib::hmatrixtdunpackq>, a, upper, tau, n)
       .define_module_function("rmatrixschur", &schur, a, n);
}
}
