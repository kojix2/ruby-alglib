# frozen_string_literal: true

require_relative '../test_helper'

class StructuredTest < Test::Unit::TestCase
  A = [[4, 2], [2, 5]].freeze

  def test_dense_factors
    [A, [[4, 2i], [-2i, 5]]].each do |a|
      factor = Alglib.lu(a)
      rhs = Alglib.multiply(a, [1, 2])
      x, = factor.solve(rhs, original: a)
      assert_operator (x.last - 2).abs, :<, DELTA
      x, = factor.solve(rhs.map { |v| [v] }, original: a)
      assert_operator (x.first.first - 1).abs, :<, DELTA
      inverse, = Alglib.inverse(a, positive_definite: true)
      assert_operator (inverse.last.last - 0.25).abs, :<, DELTA
      assert_operator factor.reciprocal_condition_number(norm: :infinity), :>, 0
      assert_operator Alglib.reciprocal_condition_number(a, kind: :positive_definite), :>, 0
      lower = Alglib.cholesky(a)
      assert_operator Alglib.reciprocal_condition_number(lower, kind: :cholesky), :>, 0
      assert_operator Alglib.reciprocal_condition_number(lower, kind: :triangular), :>, 0
      inv, = Alglib.triangular_inverse(lower, upper: false)
      assert_operator (inv.first.first - 0.5).abs, :<, DELTA
      assert_equal 0, inv.first.last
    end
    assert_in_delta 16, Alglib.determinant(A, positive_definite: true), DELTA
    assert_in_delta 16, Alglib.cholesky_determinant(Alglib.cholesky(A)), DELTA
    assert_operator Alglib.reciprocal_condition_number(A, norm: 2, kind: :positive_definite), :>, 0
  end

  def test_symmetric_products
    [A, Alglib.sparse_matrix(A)].each do |matrix|
      assert_equal [8, 12], Alglib.symmetric_multiply(matrix, [1, 2])
      assert_equal [[8], [12]], Alglib.symmetric_multiply(matrix, [[1], [2]])
      assert_equal 32, Alglib.quadratic_form(matrix, [1, 2])
    end
    assert_equal [[20, 18], [18, 29]], Alglib.gram_matrix(A)
    assert_equal [[1, 1 + 1i], [1 - 1i, 2]], Alglib.gram_matrix([[1i], [1 + 1i]])
  end

  def test_sparse_storage_and_scaling
    a = Alglib.sparse_matrix([[4, 0], [2, 5]])
    assert_nil Alglib.sparse_fetch(a, 0, 1, nil)
    assert_equal 2, Alglib.sparse_fetch(a, 1, 0)
    assert_equal({ 0 => 4 }, Alglib.sparse_row(a, 0))
    assert_equal [4, 5], Alglib.sparse_diagonal(a)
    %i[hash skyline crs].each do |format|
      b = Alglib.convert_sparse(a, format: format)
      assert_equal format, Alglib.sparse_format(b)
      assert_equal Alglib.dense_matrix(a), Alglib.dense_matrix(b)
      assert_equal({ 0 => 4 }, Alglib.sparse_row(b, 0))
      assert_equal [4, 7], Alglib.multiply(b, [1, 1])
      assert_equal [[4, 2], [0, 5]], Alglib.dense_matrix(Alglib.sparse_transpose(b))
      assert_equal format, Alglib.sparse_format(b)
    end
    scaled, rows, columns = Alglib.equilibrate_sparse(a)
    assert_equal [[4, 0], [2, 5]], Alglib.dense_matrix(Alglib.scale_sparse(scaled, rows: rows, columns: columns))
    assert_equal [[4, 0], [2, 5]], Alglib.dense_matrix(a)
    assert_raise(IndexError) { Alglib.sparse_fetch(a, 2, 0) }
  end

  def test_sparse_solvers
    a = Alglib.sparse_matrix(A)
    %i[gmres symmetric_gmres cg skyline].each do |solver|
      options = solver == :skyline ? {} : { initial: [1, 1] }
      options.merge!(preconditioner: :diagonal, residual_update: 2) if solver == :cg
      point, = Alglib.solve_sparse(a, [8, 12], method: solver, **options)
      assert_in_delta 1, point.first, DELTA
      assert_in_delta 2, point.last, DELTA
    end
    x, = Alglib.sparse_least_squares(a, [8, 12], preconditioner: :diagonal)
    assert_in_delta 1, x.first, DELTA
    x, = Alglib.sparse_least_squares(Alglib.sparse_matrix([[1]]), [2], method: :direct, regularization: 1)
    assert_in_delta 1, x.first, DELTA
    assert_raise(ArgumentError) { Alglib.solve_sparse(a, [1, 2], initial: [1, 1]) }
  end

  def test_specialized_decompositions
    assert_equal A, Alglib.symmetric_matrix([[4, 2], [0, 5]])
    fixed = Alglib.fix_cholesky(Alglib.cholesky(A), [0])
    assert_in_delta Math.sqrt(5), fixed.last.last, DELTA
    assert_equal [1, 0], fixed.first
    a = Alglib.sparse_matrix(A)
    assert_equal [8, 10], Alglib.sparse_triangular_multiply(a, [1, 2], upper: true)
    factor, pivots = Alglib.pivoted_cholesky(a)
    assert_equal 2, pivots.size
    assert_equal 2, factor.rows
    assert_equal A, Alglib.dense_matrix(a)
    expected, = Alglib.svd([[4, 2], [0, 3]])
    result, = Alglib.bidiagonal_svd([4, 3], [2])
    assert_in_delta expected.singular_values.first, result.singular_values.first, DELTA
    assert_empty Alglib.bidiagonal_svd([4, 3], [2], vectors: false).first.u
  end

  def test_warm_starts
    series = Alglib.leading_eigen_series([[[2, 1], [1, 2]], Alglib.sparse_matrix([[3, 1], [1, 3]])], count: 1)
    assert_in_delta 3, series.first.first.values.first, DELTA
    assert_in_delta 4, series.last.first.values.first, DELTA
    assert_raise(ArgumentError) { Alglib.leading_eigen_series([A, [[1]]], count: 1) }
  end
end
