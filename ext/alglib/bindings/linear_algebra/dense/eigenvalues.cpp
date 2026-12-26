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
using Basis = std::optional<Array>;

void check_mode(ae_int_t mode, ae_int_t maximum)
{
    if (mode < 0 || mode > maximum)
    {
        throw std::invalid_argument("unsupported eigenvector mode");
    }
}

void check_indices(ae_int_t first, ae_int_t last, ae_int_t order)
{
    if (first < 0 || last < first || last >= order)
    {
        throw std::invalid_argument("eigenvalue indices must define an inclusive interval within the matrix order");
    }
}

void check_interval(double lower, double upper)
{
    if (!(lower <= upper))
    {
        throw std::invalid_argument("lower eigenvalue bound must not exceed the upper bound");
    }
}

template <typename Matrix>
Array eigen_result(bool success, const real_1d_array &values, ae_int_t count, const Matrix &vectors)
{
    Array result;
    result.push(success);
    if (success)
    {
        result.push(to_ruby(values, count));
        result.push(count == 0 ? Array() : to_ruby(vectors));
    }
    else
    {
        result.push(Object(Qnil));
        result.push(Object(Qnil));
    }
    return result;
}

template <typename Matrix, auto function>
Array symmetric(Array input, bool upper, ae_int_t vectors, Length size)
{
    check_mode(vectors, 1);
    const auto matrix = read_matrix<Matrix>(input);
    const auto n = square_dimension(matrix, size, 0);
    real_1d_array values;
    Matrix basis;
    const bool success = function(matrix, n, vectors, upper, values, basis, alglib::xdefault);
    return eigen_result(success, values, n, basis);
}

template <typename Matrix, auto function>
Array symmetric_range(Array input, bool upper, double lower, double higher, ae_int_t vectors, Length size)
{
    check_mode(vectors, 1);
    check_interval(lower, higher);
    const auto matrix = read_matrix<Matrix>(input);
    const auto n = square_dimension(matrix, size, 0);
    real_1d_array values;
    Matrix basis;
    ae_int_t count = 0;
    const bool success = function(matrix, n, vectors, upper, lower, higher, count, values, basis, alglib::xdefault);
    return eigen_result(success, values, count, basis);
}

template <typename Matrix, auto function>
Array symmetric_indices(Array input, bool upper, ae_int_t first, ae_int_t last, ae_int_t vectors, Length size)
{
    check_mode(vectors, 1);
    const auto matrix = read_matrix<Matrix>(input);
    const auto n = square_dimension(matrix, size, 0);
    check_indices(first, last, n);
    real_1d_array values;
    Matrix basis;
    const bool success = function(matrix, n, vectors, upper, first, last, values, basis, alglib::xdefault);
    return eigen_result(success, values, last - first + 1, basis);
}

Array nonsymmetric(Array input, ae_int_t vectors, Length size)
{
    check_mode(vectors, 3);
    const auto matrix = read_matrix<RealMatrix>(input);
    const auto n = square_dimension(matrix, size, 0);
    real_1d_array real_parts, imaginary_parts;
    RealMatrix left, right;
    const bool success = alglib::rmatrixevd(matrix, n, vectors, real_parts, imaginary_parts, left, right);
    Array result;
    result.push(success);
    if (success)
    {
        result.push(to_ruby(real_parts));
        result.push(to_ruby(imaginary_parts));
        result.push(to_ruby(left));
        result.push(to_ruby(right));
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

struct TridiagonalProblem
{
    ae_int_t order;
    real_1d_array diagonal;
    real_1d_array off_diagonal;
    RealMatrix basis;
};

TridiagonalProblem tridiagonal_problem(Array diagonal, Array off_diagonal, ae_int_t vectors, Basis transform,
                                       Length size)
{
    const ae_int_t n = dimension(size, diagonal.size(), 0);
    RealMatrix basis;
    if (vectors == 1)
    {
        if (!transform)
        {
            throw std::invalid_argument("eigenvector mode 1 requires a transformation matrix");
        }
        basis = real_matrix(*transform, n, n);
    }
    return {n, real_vector(diagonal, n), real_vector(off_diagonal, std::max<ae_int_t>(0, n - 1)), basis};
}

Array tridiagonal(Array diagonal, Array off_diagonal, ae_int_t vectors, Basis transform, Length size)
{
    check_mode(vectors, 3);
    auto problem = tridiagonal_problem(diagonal, off_diagonal, vectors, transform, size);
    const bool success = alglib::smatrixtdevd(problem.diagonal, problem.off_diagonal, problem.order, vectors, problem.basis);
    return eigen_result(success, problem.diagonal, problem.order, problem.basis);
}

Array tridiagonal_range(Array diagonal, Array off_diagonal, double lower, double upper, ae_int_t vectors,
                        Basis transform, Length size)
{
    check_mode(vectors, 2);
    check_interval(lower, upper);
    auto problem = tridiagonal_problem(diagonal, off_diagonal, vectors, transform, size);
    ae_int_t count = 0;
    const bool success = alglib::smatrixtdevdr(problem.diagonal, problem.off_diagonal, problem.order, vectors,
                                              lower, upper, count, problem.basis);
    return eigen_result(success, problem.diagonal, count, problem.basis);
}

Array tridiagonal_indices(Array diagonal, Array off_diagonal, ae_int_t first, ae_int_t last, ae_int_t vectors,
                          Basis transform, Length size)
{
    check_mode(vectors, 2);
    auto problem = tridiagonal_problem(diagonal, off_diagonal, vectors, transform, size);
    check_indices(first, last, problem.order);
    const bool success = alglib::smatrixtdevdi(problem.diagonal, problem.off_diagonal, problem.order, vectors,
                                              first, last, problem.basis);
    return eigen_result(success, problem.diagonal, last - first + 1, problem.basis);
}

void check_problem_type(ae_int_t problem)
{
    if (problem < 1 || problem > 3)
    {
        throw std::invalid_argument("generalized eigenproblem type must be 1, 2, or 3");
    }
}

Array generalized(Array lhs, bool upper_lhs, Array rhs, bool upper_rhs, ae_int_t problem,
                  ae_int_t vectors, Length size)
{
    check_mode(vectors, 1);
    check_problem_type(problem);
    const auto a = read_system<RealMatrix>(lhs, size);
    const auto b = read_system<RealMatrix>(rhs, a.rows());
    real_1d_array values;
    RealMatrix basis;
    const auto n = a.rows();
    const bool success = alglib::smatrixgevd(a, n, upper_lhs, b, upper_rhs, vectors, problem, values, basis);
    return eigen_result(success, values, n, basis);
}

Array generalized_reduce(Array lhs, bool upper_lhs, Array rhs, bool upper_rhs, ae_int_t problem, Length size)
{
    check_problem_type(problem);
    Rice::detail::protect(rb_check_frozen, lhs.value());
    auto a = read_system<RealMatrix>(lhs, size);
    const auto b = read_system<RealMatrix>(rhs, a.rows());
    RealMatrix transform;
    bool upper;
    const auto n = a.rows();
    const bool success = alglib::smatrixgevdreduce(a, n, upper_lhs, b, upper_rhs, problem, transform, upper);
    Array result;
    result.push(success);
    if (success)
    {
        replace_region(lhs, a, n, n, triangle(upper_lhs));
        result.push(to_ruby(transform));
        result.push(upper);
    }
    else
    {
        result.push(Object(Qnil));
        result.push(Object(Qnil));
    }
    return result;
}
}

void bind_eigenvalues(Module raw)
{
    const Arg a("matrix"), upper("upper"), lower_bound("lower_bound"), upper_bound("upper_bound");
    const Arg first("first"), last("last"), d("diagonal"), e("off_diagonal");
    const auto n = Arg("n") = Length{};
    const auto vectors = Arg("vectors") = ae_int_t{1};
    const auto tri_vectors = Arg("vectors") = ae_int_t{2};
    const auto transform = Arg("transform") = Basis{};
    const auto problem = Arg("problem") = ae_int_t{1};

    raw.define_module_function("smatrixevd", &symmetric<RealMatrix, alglib::smatrixevd>, a, upper, vectors, n)
       .define_module_function("hmatrixevd", &symmetric<ComplexMatrix, alglib::hmatrixevd>, a, upper, vectors, n)
       .define_module_function("smatrixevdr", &symmetric_range<RealMatrix, alglib::smatrixevdr>,
                               a, upper, lower_bound, upper_bound, vectors, n)
       .define_module_function("hmatrixevdr", &symmetric_range<ComplexMatrix, alglib::hmatrixevdr>,
                               a, upper, lower_bound, upper_bound, vectors, n)
       .define_module_function("smatrixevdi", &symmetric_indices<RealMatrix, alglib::smatrixevdi>,
                               a, upper, first, last, vectors, n)
       .define_module_function("hmatrixevdi", &symmetric_indices<ComplexMatrix, alglib::hmatrixevdi>,
                               a, upper, first, last, vectors, n)
       .define_module_function("rmatrixevd", &nonsymmetric, a, Arg("vectors") = ae_int_t{3}, n)
       .define_module_function("smatrixtdevd", &tridiagonal, d, e, tri_vectors, transform, n)
       .define_module_function("smatrixtdevdr", &tridiagonal_range,
                               d, e, lower_bound, upper_bound, tri_vectors, transform, n)
       .define_module_function("smatrixtdevdi", &tridiagonal_indices,
                               d, e, first, last, tri_vectors, transform, n)
       .define_module_function("smatrixgevd", &generalized,
                               a, Arg("upper"), Arg("metric"), Arg("metric_upper"), problem, vectors, n)
       .define_module_function("smatrixgevdreduce", &generalized_reduce,
                               a, Arg("upper"), Arg("metric"), Arg("metric_upper"), problem, n);
}
}
