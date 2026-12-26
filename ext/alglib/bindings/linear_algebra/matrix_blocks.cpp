#include "bindings.hpp"
#include "linear_algebra/matrix_blocks.hpp"
#include "linalg.h"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace matrix_blocks;

template <typename Matrix, auto function, bool transpose>
Array copy_block(ae_int_t m, ae_int_t n, Array input, ae_int_t row, ae_int_t column,
                 Array output, ae_int_t target_row, ae_int_t target_column)
{
    const auto source = read_block<Matrix>(input, MatrixBlock{m, n, row, column});
    const MatrixBlock destination{transpose ? n : m, transpose ? m : n, target_row, target_column};
    auto target = output_block<Matrix>(output, destination, false);
    function(m, n, source, 0, 0, target, 0, 0, alglib::xdefault);
    return write_block(output, target, destination);
}

Array copy_vector(ae_int_t count, Array input, ae_int_t offset, Array output, ae_int_t target_offset)
{
    Rice::detail::protect(rb_check_frozen, output.value());
    check_slice_size(output, target_offset, count);
    const auto source = real_vector_slice(input, offset, count);
    alglib::real_1d_array values;
    values.setlength(count);
    alglib::rvectorcopy(count, source, 0, values, 0);
    return write_slice(output, values, target_offset);
}

Array generalized_copy(ae_int_t m, ae_int_t n, double alpha, Array input, ae_int_t row, ae_int_t column,
                       double beta, Array output, ae_int_t target_row, ae_int_t target_column)
{
    const MatrixBlock destination{m, n, target_row, target_column};
    auto target = output_block<RealMatrix>(output, destination, beta != 0.0);
    const auto source = alpha == 0.0 ? RealMatrix{} : real_matrix_block(input, MatrixBlock{m, n, row, column});
    alglib::rmatrixgencopy(m, n, alpha, source, 0, 0, beta, target, 0, 0);
    return write_block(output, target, destination);
}

template <typename Matrix, auto function>
Array rank_one(ae_int_t m, ae_int_t n, Array a, ae_int_t row, ae_int_t column,
               Array u, ae_int_t u_offset, Array v, ae_int_t v_offset)
{
    const MatrixBlock block{m, n, row, column};
    auto output = output_block<Matrix>(a, block, true);
    const auto left = read_slice<Matrix>(u, u_offset, m);
    const auto right = read_slice<Matrix>(v, v_offset, n);
    function(m, n, output, 0, 0, left, 0, right, 0, alglib::xdefault);
    return write_block(a, output, block);
}

Array rank_one_scaled(ae_int_t m, ae_int_t n, Array a, ae_int_t row, ae_int_t column, double alpha,
                      Array u, ae_int_t u_offset, Array v, ae_int_t v_offset)
{
    const MatrixBlock block{m, n, row, column};
    auto output = output_block<RealMatrix>(a, block, true);
    const auto left = read_slice<RealMatrix>(u, u_offset, m);
    const auto right = read_slice<RealMatrix>(v, v_offset, n);
    alglib::rmatrixger(m, n, output, 0, 0, alpha, left, 0, right, 0);
    return write_block(a, output, block);
}

Array enforce_symmetry(Array output, bool upper, Length n)
{
    const auto order = dimension(n, output.size(), 0);
    const MatrixBlock block{order, order, 0, 0};
    auto matrix = output_block<RealMatrix>(output, block, false);
    for (ae_int_t i = 0; i < order; ++i)
    {
        const auto start = upper ? i : 0;
        const auto stop = upper ? order : i + 1;
        const auto values = real_vector_slice(Array(output[i]), start, stop - start);
        for (ae_int_t j = start; j < stop; ++j)
        {
            matrix[i][j] = values[j - start];
        }
    }
    alglib::rmatrixenforcesymmetricity(matrix, order, upper);
    return write_block(output, matrix, block, triangle(!upper));
}
}

void bind_matrix_blocks(Module raw)
{
    const Arg m("m"), n("n"), a("a"), ia("ia"), ja("ja"), b("b"), ib("ib"), jb("jb");
    const Arg u("u"), iu("iu"), v("v"), iv("iv"), alpha("alpha"), beta("beta");
    raw.define_module_function("rmatrixcopy", &copy_block<RealMatrix, alglib::rmatrixcopy, false>,
                               m, n, a, ia, ja, b, ib, jb)
       .define_module_function("cmatrixcopy", &copy_block<ComplexMatrix, alglib::cmatrixcopy, false>,
                               m, n, a, ia, ja, b, ib, jb)
       .define_module_function("rmatrixtranspose", &copy_block<RealMatrix, alglib::rmatrixtranspose, true>,
                               m, n, a, ia, ja, b, ib, jb)
       .define_module_function("cmatrixtranspose", &copy_block<ComplexMatrix, alglib::cmatrixtranspose, true>,
                               m, n, a, ia, ja, b, ib, jb)
       .define_module_function("rvectorcopy", &copy_vector, n, a, ia, b, ib)
       .define_module_function("rmatrixgencopy", &generalized_copy, m, n, alpha, a, ia, ja, beta, b, ib, jb)
       .define_module_function("rmatrixger", &rank_one_scaled, m, n, a, ia, ja, alpha, u, iu, v, iv)
       .define_module_function("rmatrixrank1", &rank_one<RealMatrix, alglib::rmatrixrank1>,
                               m, n, a, ia, ja, u, iu, v, iv)
       .define_module_function("cmatrixrank1", &rank_one<ComplexMatrix, alglib::cmatrixrank1>,
                               m, n, a, ia, ja, u, iu, v, iv)
       .define_module_function("rmatrixenforcesymmetricity", &enforce_symmetry, a, Arg("upper"), Arg("n") = Length{});
}
}
