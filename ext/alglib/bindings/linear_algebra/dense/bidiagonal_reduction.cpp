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
using Operand = std::optional<Array>;

Array reduce(Array input, Length rows, Length columns)
{
    Rice::detail::protect(rb_check_frozen, input.value());
    auto matrix = real_matrix(input);
    const auto m = dimension(rows, matrix.rows(), 0);
    const auto n = dimension(columns, matrix.cols(), 0);
    real_1d_array tauq, taup;
    alglib::rmatrixbd(matrix, m, n, tauq, taup);
    if (m > 0 && n > 0)
    {
        replace_region(input, matrix, m, n);
    }
    Array result;
    result.push(to_ruby(tauq));
    result.push(to_ruby(taup));
    return result;
}

template <auto function, bool q>
Array unpack(Array input, Array reflectors, Length vectors, Length rows, Length columns)
{
    const auto matrix = real_matrix(input);
    const auto m = dimension(rows, matrix.rows(), 0);
    const auto n = dimension(columns, matrix.cols(), 0);
    const auto count = dimension(vectors, q ? m : n, 0);
    const auto tau = real_vector(reflectors, std::min(m, n));
    RealMatrix output;
    function(matrix, m, n, tau, count, output, alglib::xdefault);
    return to_ruby(output);
}

Array diagonals(Array input, Length rows, Length columns)
{
    const auto matrix = real_matrix(input);
    const auto m = dimension(rows, matrix.rows(), 0);
    const auto n = dimension(columns, matrix.cols(), 0);
    bool upper = m >= n;
    real_1d_array diagonal, off_diagonal;
    alglib::rmatrixbdunpackdiagonals(matrix, m, n, upper, diagonal, off_diagonal);
    Array result;
    result.push(upper);
    result.push(to_ruby(diagonal));
    result.push(to_ruby(off_diagonal, std::max<ae_int_t>(0, diagonal.length() - 1)));
    return result;
}

template <auto function, bool q>
Array multiply(Array input, Array reflectors, Array z, bool from_right, bool transpose,
               Length rows, Length columns, Length z_rows, Length z_columns)
{
    Rice::detail::protect(rb_check_frozen, z.value());
    const auto matrix = real_matrix(input);
    const auto m = dimension(rows, matrix.rows(), 0);
    const auto n = dimension(columns, matrix.cols(), 0);
    auto output = real_matrix(z);
    const auto zr = dimension(z_rows, output.rows(), 0);
    const auto zc = dimension(z_columns, output.cols(), 0);
    if (m == 0 || n == 0 || zr == 0 || zc == 0)
    {
        return z;
    }
    if ((from_right ? zc : zr) != (q ? m : n))
    {
        throw std::invalid_argument("target dimensions do not match the side of the bidiagonal factor");
    }
    const auto tau = real_vector(reflectors, std::min(m, n));
    function(matrix, m, n, tau, output, zr, zc, from_right, transpose, alglib::xdefault);
    replace_region(z, output, zr, zc);
    return z;
}

struct Accumulator
{
    RealMatrix matrix;
    ae_int_t count;
};

Accumulator load_accumulator(const Operand &operand, Length count, ae_int_t n, bool rows)
{
    if (!operand)
    {
        if (count.value_or(0) != 0)
        {
            throw std::invalid_argument("a nonzero accumulator extent requires a matrix");
        }
        return {RealMatrix{}, 0};
    }
    ae_int_t available = operand->size();
    if (!rows && available > 0)
    {
        const auto first = (*operand)[0];
        if (first.rb_type() != RUBY_T_ARRAY)
        {
            throw std::invalid_argument("an accumulator row must be an Array");
        }
        available = Array(first).size();
    }
    const auto extent = dimension(count, available, 0);
    auto active = extent == 0 ? RealMatrix{} : real_matrix(*operand, rows ? extent : n, rows ? n : extent);
    return {std::move(active), extent};
}

Array bidiagonal_svd(Array diagonal, Array off_diagonal, bool upper, bool fractional,
                     Operand u, Operand c, Operand vt, Length size, Length u_rows, Length c_columns, Length vt_columns)
{
    const auto n = dimension(size, diagonal.size(), 0);
    auto values = real_vector(diagonal, n);
    const auto off = real_vector(off_diagonal, std::max<ae_int_t>(0, n - 1));
    auto left = load_accumulator(u, u_rows, n, true);
    auto projection = load_accumulator(c, c_columns, n, false);
    auto right = load_accumulator(vt, vt_columns, n, false);
    const bool success = alglib::rmatrixbdsvd(values, off, n, upper, fractional, left.matrix, left.count,
                                             projection.matrix, projection.count, right.matrix, right.count);
    Array result;
    result.push(success);
    if (success)
    {
        result.push(to_ruby(values));
        result.push(to_ruby(left.matrix));
        result.push(to_ruby(projection.matrix));
        result.push(to_ruby(right.matrix));
    }
    else
    {
        for (int i = 0; i < 4; ++i)
        {
            result.push(Object(Qnil));
        }
    }
    return result;
}
}

void bind_bidiagonal_reduction(Module raw)
{
    const Arg a("matrix"), tau("reflectors"), z("target"), right("from_right"), transpose("transpose");
    const auto rows = Arg("rows") = Length{};
    const auto columns = Arg("columns") = Length{};
    const auto z_rows = Arg("target_rows") = Length{};
    const auto z_columns = Arg("target_columns") = Length{};

    raw.define_module_function("rmatrixbd", &reduce, a, rows, columns)
       .define_module_function("rmatrixbdunpackq", &unpack<alglib::rmatrixbdunpackq, true>,
                               a, tau, Arg("q_columns") = Length{}, rows, columns)
       .define_module_function("rmatrixbdunpackpt", &unpack<alglib::rmatrixbdunpackpt, false>,
                               a, tau, Arg("pt_rows") = Length{}, rows, columns)
       .define_module_function("rmatrixbdunpackdiagonals", &diagonals, a, rows, columns)
       .define_module_function("rmatrixbdmultiplybyq", &multiply<alglib::rmatrixbdmultiplybyq, true>,
                               a, tau, z, right, transpose, rows, columns, z_rows, z_columns)
       .define_module_function("rmatrixbdmultiplybyp", &multiply<alglib::rmatrixbdmultiplybyp, false>,
                               a, tau, z, right, transpose, rows, columns, z_rows, z_columns)
       .define_module_function("rmatrixbdsvd", &bidiagonal_svd, Arg("diagonal"), Arg("off_diagonal"),
                               Arg("upper"), Arg("fractional_accuracy") = false, Arg("u") = Operand{},
                               Arg("c") = Operand{}, Arg("vt") = Operand{}, Arg("n") = Length{},
                               Arg("u_rows") = Length{}, Arg("c_columns") = Length{}, Arg("vt_columns") = Length{});
}
}
