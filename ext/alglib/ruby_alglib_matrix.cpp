#include "alglib_converters.h"
#include "linalg.h"
#include <algorithm>
#include <optional>
#include <type_traits>

namespace
{
using alglib::ae_int_t;
using RealMatrix = alglib::real_2d_array;
using ComplexMatrix = alglib::complex_2d_array;
using Report = alglib::matinvreport;
using Length = std::optional<ae_int_t>;

template <typename Matrix>
Matrix read_matrix(Array values)
{
    if constexpr (std::is_same_v<Matrix, RealMatrix>)
    {
        return ruby_array_to_real_2d_array(values);
    }
    else
    {
        return ruby_array_to_complex_2d_array(values);
    }
}

double ruby_number(double value) { return value; }
std::complex<double> ruby_number(const alglib::complex &value) { return {value.x, value.y}; }

ae_int_t dimension(Length size, ae_int_t limit)
{
    const ae_int_t result = size.value_or(limit);
    if (result <= 0 || result > limit)
    {
        throw std::invalid_argument("requested matrix dimensions exceed the input size or are empty");
    }
    return result;
}

template <typename Matrix>
ae_int_t square_dimension(const Matrix &matrix, Length size)
{
    if (!size && matrix.rows() != matrix.cols())
    {
        throw std::invalid_argument("the matrix must be square when n is omitted");
    }
    return dimension(size, std::min(matrix.rows(), matrix.cols()));
}

enum class Portion { All, Upper, Lower };

Portion triangle(bool upper) { return upper ? Portion::Upper : Portion::Lower; }

template <typename Matrix>
void replace_region(Array values, const Matrix &matrix, ae_int_t rows, ae_int_t columns,
                    Portion portion = Portion::All, bool keep_diagonal = false)
{
    Array result(Rice::detail::protect(rb_ary_dup, values.value()));
    for (ae_int_t i = 0; i < rows; ++i)
    {
        Array row(Rice::detail::protect(rb_ary_dup, values[i].value()));
        const ae_int_t start = portion == Portion::Upper ? i : 0;
        const ae_int_t end = portion == Portion::Lower ? i + 1 : columns;
        for (ae_int_t j = start; j < end; ++j)
        {
            if (!keep_diagonal || i != j)
            {
                row[j] = ruby_number(matrix[i][j]);
            }
        }
        result[i] = row;
    }
    Rice::detail::protect(rb_ary_replace, values.value(), result.value());
}

alglib::integer_1d_array lu_pivots(Array values, ae_int_t n)
{
    if (values.size() < n)
    {
        throw std::invalid_argument("the LU pivot array is shorter than the matrix order");
    }
    Array prefix(Rice::detail::protect(rb_ary_subseq, values.value(), 0L, static_cast<long>(n)));
    auto pivots = ruby_array_to_integer_1d_array(prefix);
    for (ae_int_t i = 0; i < n; ++i)
    {
        if (pivots[i] < i || pivots[i] >= n)
        {
            throw std::invalid_argument("each LU pivot must be between its row and the final matrix row");
        }
    }
    return pivots;
}

template <typename Matrix>
using LU = void (*)(Matrix &, ae_int_t, ae_int_t, alglib::integer_1d_array &, alglib::xparams);
template <typename Matrix, typename Scalar>
using Det = Scalar (*)(const Matrix &, ae_int_t, alglib::xparams);
template <typename Matrix, typename Scalar>
using LUDet = Scalar (*)(const Matrix &, const alglib::integer_1d_array &, ae_int_t, alglib::xparams);
template <typename Matrix>
using Cholesky = bool (*)(Matrix &, ae_int_t, bool, alglib::xparams);
template <typename Matrix>
using Inverse = void (*)(Matrix &, ae_int_t, Report &, alglib::xparams);
template <typename Matrix>
using LUInverse = void (*)(Matrix &, const alglib::integer_1d_array &, ae_int_t, Report &, alglib::xparams);
template <typename Matrix>
using TriangleInverse = void (*)(Matrix &, ae_int_t, bool, Report &, alglib::xparams);
template <typename Matrix>
using TriangularInverse = void (*)(Matrix &, ae_int_t, bool, bool, Report &, alglib::xparams);

template <typename Matrix, LU<Matrix> function>
Array lu(Array values, Length m, Length n)
{
    Rice::detail::protect(rb_check_frozen, values.value());
    auto matrix = read_matrix<Matrix>(values);
    const ae_int_t rows = dimension(m, matrix.rows());
    const ae_int_t cols = dimension(n, matrix.cols());
    alglib::integer_1d_array pivots;
    function(matrix, rows, cols, pivots, alglib::xdefault);
    replace_region(values, matrix, rows, cols);
    return integer_1d_array_to_ruby_array(pivots);
}

template <typename Matrix, typename Scalar, Det<Matrix, Scalar> function>
auto determinant(Array values, Length n)
{
    const auto matrix = read_matrix<Matrix>(values);
    return ruby_number(function(matrix, square_dimension(matrix, n), alglib::xdefault));
}

template <typename Matrix, typename Scalar, LUDet<Matrix, Scalar> function>
auto lu_determinant(Array values, Array pivots, Length n)
{
    const auto matrix = read_matrix<Matrix>(values);
    const ae_int_t size = square_dimension(matrix, n);
    return ruby_number(function(matrix, lu_pivots(pivots, size), size, alglib::xdefault));
}

double spd_determinant(Array values, bool upper, Length n)
{
    const auto matrix = read_matrix<RealMatrix>(values);
    return alglib::spdmatrixdet(matrix, square_dimension(matrix, n), upper);
}

template <typename Matrix, Cholesky<Matrix> function>
bool cholesky(Array values, bool upper, Length n)
{
    Rice::detail::protect(rb_check_frozen, values.value());
    auto matrix = read_matrix<Matrix>(values);
    const ae_int_t size = square_dimension(matrix, n);
    const bool success = function(matrix, size, upper, alglib::xdefault);
    if (success)
    {
        replace_region(values, matrix, size, size, triangle(upper));
    }
    return success;
}

template <typename Matrix, Inverse<Matrix> function>
Report inverse(Array values, Length n)
{
    Rice::detail::protect(rb_check_frozen, values.value());
    auto matrix = read_matrix<Matrix>(values);
    const ae_int_t size = square_dimension(matrix, n);
    Report report;
    function(matrix, size, report, alglib::xdefault);
    replace_region(values, matrix, size, size);
    return report;
}

template <typename Matrix, LUInverse<Matrix> function>
Report lu_inverse(Array values, Array pivots, Length n)
{
    Rice::detail::protect(rb_check_frozen, values.value());
    auto matrix = read_matrix<Matrix>(values);
    const ae_int_t size = square_dimension(matrix, n);
    Report report;
    function(matrix, lu_pivots(pivots, size), size, report, alglib::xdefault);
    replace_region(values, matrix, size, size);
    return report;
}

template <typename Matrix, TriangleInverse<Matrix> function>
Report positive_definite_inverse(Array values, bool upper, Length n)
{
    Rice::detail::protect(rb_check_frozen, values.value());
    auto matrix = read_matrix<Matrix>(values);
    const ae_int_t size = square_dimension(matrix, n);
    Report report;
    function(matrix, size, upper, report, alglib::xdefault);
    if (report.terminationtype < 0)
    {
        using Entry = std::remove_reference_t<decltype(matrix[0][0])>;
        for (ae_int_t row = 0; row < size; ++row)
        {
            const ae_int_t start = upper ? row : 0;
            const ae_int_t end = upper ? size : row + 1;
            for (ae_int_t col = start; col < end; ++col)
            {
                matrix[row][col] = Entry{};
            }
        }
    }
    replace_region(values, matrix, size, size, triangle(upper));
    return report;
}

template <typename Matrix, TriangularInverse<Matrix> function>
Report triangular_inverse(Array values, bool upper, bool unit, Length n)
{
    Rice::detail::protect(rb_check_frozen, values.value());
    auto matrix = read_matrix<Matrix>(values);
    const ae_int_t size = square_dimension(matrix, n);
    Report report;
    function(matrix, size, upper, unit, report, alglib::xdefault);
    const bool success = report.terminationtype > 0;
    replace_region(values, matrix, size, size, success ? triangle(upper) : Portion::All, unit && success);
    return report;
}
}

void init_alglib_matrix(Module raw)
{
    define_class_under<Report>(raw, "MatrixInverseReport")
        .define_method("terminationtype", [](const Report &report) { return report.terminationtype; })
        .define_method("r1", [](const Report &report) { return report.r1; })
        .define_method("rinf", [](const Report &report) { return report.rinf; });

    const auto n = Arg("n") = Length{};
    const auto m = Arg("m") = Length{};
    const auto unit = Arg("unit") = false;
    raw.define_module_function("rmatrixlu", &lu<RealMatrix, alglib::rmatrixlu>, Arg("matrix"), m, n)
       .define_module_function("cmatrixlu", &lu<ComplexMatrix, alglib::cmatrixlu>, Arg("matrix"), m, n)
       .define_module_function("rmatrixdet", &determinant<RealMatrix, double, alglib::rmatrixdet>, Arg("matrix"), n)
       .define_module_function("cmatrixdet", &determinant<ComplexMatrix, alglib::complex, alglib::cmatrixdet>,
                               Arg("matrix"), n)
       .define_module_function("rmatrixludet", &lu_determinant<RealMatrix, double, alglib::rmatrixludet>,
                               Arg("matrix"), Arg("pivots"), n)
       .define_module_function("cmatrixludet", &lu_determinant<ComplexMatrix, alglib::complex, alglib::cmatrixludet>,
                               Arg("matrix"), Arg("pivots"), n)
       .define_module_function("spdmatrixdet", &spd_determinant, Arg("matrix"), Arg("upper"), n)
       .define_module_function("spdmatrixcholeskydet", &determinant<RealMatrix, double, alglib::spdmatrixcholeskydet>,
                               Arg("factor"), n)
       .define_module_function("spdmatrixcholesky", &cholesky<RealMatrix, alglib::spdmatrixcholesky>,
                               Arg("matrix"), Arg("upper"), n)
       .define_module_function("hpdmatrixcholesky", &cholesky<ComplexMatrix, alglib::hpdmatrixcholesky>,
                               Arg("matrix"), Arg("upper"), n)
       .define_module_function("rmatrixinverse", &inverse<RealMatrix, alglib::rmatrixinverse>, Arg("matrix"), n)
       .define_module_function("cmatrixinverse", &inverse<ComplexMatrix, alglib::cmatrixinverse>, Arg("matrix"), n)
       .define_module_function("rmatrixluinverse", &lu_inverse<RealMatrix, alglib::rmatrixluinverse>,
                               Arg("matrix"), Arg("pivots"), n)
       .define_module_function("cmatrixluinverse", &lu_inverse<ComplexMatrix, alglib::cmatrixluinverse>,
                               Arg("matrix"), Arg("pivots"), n)
       .define_module_function("spdmatrixinverse", &positive_definite_inverse<RealMatrix, alglib::spdmatrixinverse>,
                               Arg("matrix"), Arg("upper"), n)
       .define_module_function("hpdmatrixinverse", &positive_definite_inverse<ComplexMatrix, alglib::hpdmatrixinverse>,
                               Arg("matrix"), Arg("upper"), n)
       .define_module_function("spdmatrixcholeskyinverse",
                               &positive_definite_inverse<RealMatrix, alglib::spdmatrixcholeskyinverse>,
                               Arg("factor"), Arg("upper"), n)
       .define_module_function("hpdmatrixcholeskyinverse",
                               &positive_definite_inverse<ComplexMatrix, alglib::hpdmatrixcholeskyinverse>,
                               Arg("factor"), Arg("upper"), n)
       .define_module_function("rmatrixtrinverse", &triangular_inverse<RealMatrix, alglib::rmatrixtrinverse>,
                               Arg("matrix"), Arg("upper"), unit, n)
       .define_module_function("cmatrixtrinverse", &triangular_inverse<ComplexMatrix, alglib::cmatrixtrinverse>,
                               Arg("matrix"), Arg("upper"), unit, n);
}
