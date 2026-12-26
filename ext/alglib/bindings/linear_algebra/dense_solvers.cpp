#include "bindings.hpp"
#include "linear_algebra/dense_inputs.hpp"
#include "solvers.h"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace dense_inputs;
using alglib::integer_1d_array;
using Report = alglib::densesolverreport;
using LSReport = alglib::densesolverlsreport;

template <typename Matrix>
using Vector = std::conditional_t<std::is_same_v<Matrix, RealMatrix>,
                                  alglib::real_1d_array, alglib::complex_1d_array>;

template <typename Matrix, typename Rhs, typename... BeforeRhs>
using Reported = void (*)(const Matrix &, BeforeRhs..., const Rhs &, Rhs &, Report &, alglib::xparams);

template <typename Matrix, typename Rhs, typename... BeforeRhs>
using Fast = bool (*)(const Matrix &, BeforeRhs..., Rhs &, alglib::xparams);

template <typename Matrix>
using RefinedMatrixSolve = void (*)(const Matrix &, const Matrix &, bool, Matrix &, Report &, alglib::xparams);

template <typename Matrix>
Matrix read_block(const Array &input, ae_int_t rows, ae_int_t columns)
{
    if constexpr (std::is_same_v<Matrix, RealMatrix>)
    {
        return real_matrix(input, rows, columns);
    }
    else
    {
        return complex_matrix(input, rows, columns);
    }
}

template <typename Matrix>
Matrix read_system(const Array &input, Length n)
{
    if (n)
    {
        const ae_int_t order = dimension(n, input.size());
        return read_block<Matrix>(input, order, order);
    }
    Matrix matrix = read_matrix<Matrix>(input);
    square_dimension(matrix, n);
    return matrix;
}

template <typename Matrix>
Vector<Matrix> read_rhs(const Array &input, ae_int_t size)
{
    if constexpr (std::is_same_v<Matrix, RealMatrix>)
    {
        return real_vector(input, size);
    }
    else
    {
        return complex_vector(input, size);
    }
}

template <typename Matrix>
Matrix read_rhs_matrix(const Array &input, ae_int_t rows, Length m)
{
    if (input.size() < rows || input[0].rb_type() != RUBY_T_ARRAY)
    {
        throw std::invalid_argument("the right-hand side must provide a row for each equation");
    }
    const ae_int_t columns = dimension(m, Array(input[0]).size());
    return read_block<Matrix>(input, rows, columns);
}

template <typename Rhs, typename Solver, typename... Args>
Array reported(Solver function, const Rhs &input, const Args &...args)
{
    Rhs solution;
    Report report;
    function(args..., input, solution, report, alglib::xdefault);
    Array result;
    result.push(to_ruby(solution));
    result.push(std::move(report), true);
    return result;
}

template <typename Matrix, Reported<Matrix, Vector<Matrix>> function>
Array general_vector(Array a, Array b, Length n)
{
    const auto matrix = read_system<Matrix>(a, n);
    return reported(function, read_rhs<Matrix>(b, matrix.rows()), matrix);
}

template <typename Matrix, RefinedMatrixSolve<Matrix> function>
Array general_matrix(Array a, Array b, bool refine, Length n, Length m)
{
    const auto matrix = read_system<Matrix>(a, n);
    const auto input = read_rhs_matrix<Matrix>(b, matrix.rows(), m);
    return reported([refine](const Matrix &a, const Matrix &b, Matrix &x, Report &rep, alglib::xparams params) {
        function(a, b, refine, x, rep, params);
    }, input, matrix);
}

template <typename Matrix, Reported<Matrix, Vector<Matrix>, const integer_1d_array &> function>
Array lu_vector(Array a, Array p, Array b, Length n)
{
    const auto matrix = read_system<Matrix>(a, n);
    const auto pivots = lu_pivots(p, matrix.rows());
    return reported(function, read_rhs<Matrix>(b, matrix.rows()), matrix, pivots);
}

template <typename Matrix, Reported<Matrix, Matrix, const integer_1d_array &> function>
Array lu_matrix(Array a, Array p, Array b, Length n, Length m)
{
    const auto matrix = read_system<Matrix>(a, n);
    const auto pivots = lu_pivots(p, matrix.rows());
    return reported(function, read_rhs_matrix<Matrix>(b, matrix.rows(), m), matrix, pivots);
}

template <typename Matrix, Reported<Matrix, Vector<Matrix>, const Matrix &, const integer_1d_array &> function>
Array mixed_vector(Array a, Array lu, Array p, Array b, Length n)
{
    const auto matrix = read_system<Matrix>(a, n);
    const auto factors = read_system<Matrix>(lu, matrix.rows());
    const auto pivots = lu_pivots(p, matrix.rows());
    return reported(function, read_rhs<Matrix>(b, matrix.rows()), matrix, factors, pivots);
}

template <typename Matrix, Reported<Matrix, Matrix, const Matrix &, const integer_1d_array &> function>
Array mixed_matrix(Array a, Array lu, Array p, Array b, Length n, Length m)
{
    const auto matrix = read_system<Matrix>(a, n);
    const auto factors = read_system<Matrix>(lu, matrix.rows());
    const auto pivots = lu_pivots(p, matrix.rows());
    return reported(function, read_rhs_matrix<Matrix>(b, matrix.rows(), m), matrix, factors, pivots);
}

template <typename Matrix, Reported<Matrix, Vector<Matrix>, bool> function>
Array positive_vector(Array a, bool upper, Array b, Length n)
{
    const auto matrix = read_system<Matrix>(a, n);
    return reported(function, read_rhs<Matrix>(b, matrix.rows()), matrix, upper);
}

template <typename Matrix, Reported<Matrix, Matrix, bool> function>
Array positive_matrix(Array a, bool upper, Array b, Length n, Length m)
{
    const auto matrix = read_system<Matrix>(a, n);
    return reported(function, read_rhs_matrix<Matrix>(b, matrix.rows(), m), matrix, upper);
}

template <typename VectorType>
void replace_vector(Array target, const VectorType &values)
{
    Array copy(Rice::detail::protect(rb_ary_dup, target.value()));
    for (ae_int_t i = 0; i < values.length(); ++i)
    {
        copy[i] = ruby_number(values[i]);
    }
    Rice::detail::protect(rb_ary_replace, target.value(), copy.value());
}

template <typename Rhs, typename Solver, typename... Args>
bool fast(Solver function, Array target, Rhs input, const Args &...args)
{
    const bool success = function(args..., input, alglib::xdefault);
    if constexpr (std::is_same_v<Rhs, RealMatrix> || std::is_same_v<Rhs, ComplexMatrix>)
    {
        replace_region(target, input, input.rows(), input.cols());
    }
    else
    {
        replace_vector(target, input);
    }
    return success;
}

template <typename Matrix, Fast<Matrix, Vector<Matrix>> function>
bool general_vector_fast(Array a, Array b, Length n)
{
    Rice::detail::protect(rb_check_frozen, b.value());
    const auto matrix = read_system<Matrix>(a, n);
    return fast(function, b, read_rhs<Matrix>(b, matrix.rows()), matrix);
}

template <typename Matrix, Fast<Matrix, Matrix> function>
bool general_matrix_fast(Array a, Array b, Length n, Length m)
{
    Rice::detail::protect(rb_check_frozen, b.value());
    const auto matrix = read_system<Matrix>(a, n);
    return fast(function, b, read_rhs_matrix<Matrix>(b, matrix.rows(), m), matrix);
}

template <typename Matrix, Fast<Matrix, Vector<Matrix>, const integer_1d_array &> function>
bool lu_vector_fast(Array a, Array p, Array b, Length n)
{
    Rice::detail::protect(rb_check_frozen, b.value());
    const auto matrix = read_system<Matrix>(a, n);
    const auto pivots = lu_pivots(p, matrix.rows());
    return fast(function, b, read_rhs<Matrix>(b, matrix.rows()), matrix, pivots);
}

template <typename Matrix, Fast<Matrix, Matrix, const integer_1d_array &> function>
bool lu_matrix_fast(Array a, Array p, Array b, Length n, Length m)
{
    Rice::detail::protect(rb_check_frozen, b.value());
    const auto matrix = read_system<Matrix>(a, n);
    const auto pivots = lu_pivots(p, matrix.rows());
    return fast(function, b, read_rhs_matrix<Matrix>(b, matrix.rows(), m), matrix, pivots);
}

template <typename Matrix, Fast<Matrix, Vector<Matrix>, bool> function>
bool positive_vector_fast(Array a, bool upper, Array b, Length n)
{
    Rice::detail::protect(rb_check_frozen, b.value());
    const auto matrix = read_system<Matrix>(a, n);
    return fast(function, b, read_rhs<Matrix>(b, matrix.rows()), matrix, upper);
}

template <typename Matrix, Fast<Matrix, Matrix, bool> function>
bool positive_matrix_fast(Array a, bool upper, Array b, Length n, Length m)
{
    Rice::detail::protect(rb_check_frozen, b.value());
    const auto matrix = read_system<Matrix>(a, n);
    return fast(function, b, read_rhs_matrix<Matrix>(b, matrix.rows(), m), matrix, upper);
}

Array least_squares(Array a, Array b, double threshold, Length rows, Length columns)
{
    const auto data = real_matrix(a);
    const ae_int_t m = dimension(rows, data.rows());
    const ae_int_t n = dimension(columns, data.cols());
    const auto input = real_vector(b, m);
    alglib::real_1d_array solution;
    LSReport report;
    alglib::rmatrixsolvels(data, m, n, input, threshold, solution, report);
    Array result;
    result.push(to_ruby(solution));
    result.push(std::move(report), true);
    return result;
}
}

void bind_dense_solvers(Module raw)
{
    define_class_under<Report>(raw, "DenseSolverReport")
        .define_method("terminationtype", [](const Report &report) { return report.terminationtype; })
        .define_method("r1", [](const Report &report) { return report.r1; })
        .define_method("rinf", [](const Report &report) { return report.rinf; });
    define_class_under<LSReport>(raw, "DenseLeastSquaresReport")
        .define_method("terminationtype", [](const LSReport &report) { return report.terminationtype; })
        .define_method("r2", [](const LSReport &report) { return report.r2; })
        .define_method("cx", [](const LSReport &report) { return to_ruby(report.cx); })
        .define_method("n", [](const LSReport &report) { return report.n; })
        .define_method("k", [](const LSReport &report) { return report.k; });

    const Arg a("matrix"), b("rhs"), lu("factors"), p("pivots"), upper("upper");
    const auto n = Arg("n") = Length{};
    const auto m = Arg("m") = Length{};
    const auto refine = Arg("refine") = true;
    raw.define_module_function("rmatrixsolve", &general_vector<RealMatrix, alglib::rmatrixsolve>, a, b, n)
       .define_module_function("rmatrixsolvem", &general_matrix<RealMatrix, alglib::rmatrixsolvem>, a, b, refine, n, m)
       .define_module_function("rmatrixsolvefast", &general_vector_fast<RealMatrix, alglib::rmatrixsolvefast>, a, b, n)
       .define_module_function("rmatrixsolvemfast", &general_matrix_fast<RealMatrix, alglib::rmatrixsolvemfast>, a, b, n, m)
       .define_module_function("rmatrixlusolve", &lu_vector<RealMatrix, alglib::rmatrixlusolve>, lu, p, b, n)
       .define_module_function("rmatrixlusolvem", &lu_matrix<RealMatrix, alglib::rmatrixlusolvem>, lu, p, b, n, m)
       .define_module_function("rmatrixlusolvefast", &lu_vector_fast<RealMatrix, alglib::rmatrixlusolvefast>, lu, p, b, n)
       .define_module_function("rmatrixlusolvemfast", &lu_matrix_fast<RealMatrix, alglib::rmatrixlusolvemfast>, lu, p, b, n, m)
       .define_module_function("rmatrixmixedsolve", &mixed_vector<RealMatrix, alglib::rmatrixmixedsolve>, a, lu, p, b, n)
       .define_module_function("rmatrixmixedsolvem", &mixed_matrix<RealMatrix, alglib::rmatrixmixedsolvem>, a, lu, p, b, n, m)
       .define_module_function("cmatrixsolve", &general_vector<ComplexMatrix, alglib::cmatrixsolve>, a, b, n)
       .define_module_function("cmatrixsolvem", &general_matrix<ComplexMatrix, alglib::cmatrixsolvem>, a, b, refine, n, m)
       .define_module_function("cmatrixsolvefast", &general_vector_fast<ComplexMatrix, alglib::cmatrixsolvefast>, a, b, n)
       .define_module_function("cmatrixsolvemfast", &general_matrix_fast<ComplexMatrix, alglib::cmatrixsolvemfast>, a, b, n, m)
       .define_module_function("cmatrixlusolve", &lu_vector<ComplexMatrix, alglib::cmatrixlusolve>, lu, p, b, n)
       .define_module_function("cmatrixlusolvem", &lu_matrix<ComplexMatrix, alglib::cmatrixlusolvem>, lu, p, b, n, m)
       .define_module_function("cmatrixlusolvefast", &lu_vector_fast<ComplexMatrix, alglib::cmatrixlusolvefast>, lu, p, b, n)
       .define_module_function("cmatrixlusolvemfast", &lu_matrix_fast<ComplexMatrix, alglib::cmatrixlusolvemfast>, lu, p, b, n, m)
       .define_module_function("cmatrixmixedsolve", &mixed_vector<ComplexMatrix, alglib::cmatrixmixedsolve>, a, lu, p, b, n)
       .define_module_function("cmatrixmixedsolvem", &mixed_matrix<ComplexMatrix, alglib::cmatrixmixedsolvem>, a, lu, p, b, n, m)
       .define_module_function("spdmatrixsolve", &positive_vector<RealMatrix, alglib::spdmatrixsolve>, a, upper, b, n)
       .define_module_function("spdmatrixsolvem", &positive_matrix<RealMatrix, alglib::spdmatrixsolvem>, a, upper, b, n, m)
       .define_module_function("spdmatrixsolvefast", &positive_vector_fast<RealMatrix, alglib::spdmatrixsolvefast>, a, upper, b, n)
       .define_module_function("spdmatrixsolvemfast", &positive_matrix_fast<RealMatrix, alglib::spdmatrixsolvemfast>, a, upper, b, n, m)
       .define_module_function("spdmatrixcholeskysolve", &positive_vector<RealMatrix, alglib::spdmatrixcholeskysolve>, lu, upper, b, n)
       .define_module_function("spdmatrixcholeskysolvem", &positive_matrix<RealMatrix, alglib::spdmatrixcholeskysolvem>, lu, upper, b, n, m)
       .define_module_function("spdmatrixcholeskysolvefast", &positive_vector_fast<RealMatrix, alglib::spdmatrixcholeskysolvefast>,
                               lu, upper, b, n)
       .define_module_function("spdmatrixcholeskysolvemfast", &positive_matrix_fast<RealMatrix, alglib::spdmatrixcholeskysolvemfast>,
                               lu, upper, b, n, m)
       .define_module_function("hpdmatrixsolve", &positive_vector<ComplexMatrix, alglib::hpdmatrixsolve>, a, upper, b, n)
       .define_module_function("hpdmatrixsolvem", &positive_matrix<ComplexMatrix, alglib::hpdmatrixsolvem>, a, upper, b, n, m)
       .define_module_function("hpdmatrixsolvefast", &positive_vector_fast<ComplexMatrix, alglib::hpdmatrixsolvefast>, a, upper, b, n)
       .define_module_function("hpdmatrixsolvemfast", &positive_matrix_fast<ComplexMatrix, alglib::hpdmatrixsolvemfast>, a, upper, b, n, m)
       .define_module_function("hpdmatrixcholeskysolve", &positive_vector<ComplexMatrix, alglib::hpdmatrixcholeskysolve>, lu, upper, b, n)
       .define_module_function("hpdmatrixcholeskysolvem", &positive_matrix<ComplexMatrix, alglib::hpdmatrixcholeskysolvem>, lu, upper, b, n, m)
       .define_module_function("hpdmatrixcholeskysolvefast", &positive_vector_fast<ComplexMatrix, alglib::hpdmatrixcholeskysolvefast>,
                               lu, upper, b, n)
       .define_module_function("hpdmatrixcholeskysolvemfast", &positive_matrix_fast<ComplexMatrix, alglib::hpdmatrixcholeskysolvemfast>,
                               lu, upper, b, n, m)
       .define_module_function("rmatrixsolvels", &least_squares, a, b, Arg("threshold") = 0.0,
                               Arg("rows") = Length{}, Arg("columns") = Length{});
}
}
