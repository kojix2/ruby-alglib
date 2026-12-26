# frozen_string_literal: true

require_relative '../test_helper'

class RubyLinearAlgebraTest < Test::Unit::TestCase
  def test_solve_linear_accepts_real_and_complex_vectors_and_matrix_rhs
    a = [[3, 1].freeze, [1, 2].freeze].freeze
    b = [[9, Complex(2, 1)].freeze, [8, Complex(1, -3)].freeze].freeze
    real_rhs = [9, 8].freeze
    complex_rhs = b.map(&:last).freeze
    reference = RReference.evaluate('list(real = solve(a, real), complex = solve(a, b))',
                                    a: a, real: real_rhs, b: b)
    real, report = Alglib.solve_linear(a, real_rhs)
    assert_equal [2.0, 3.0], real
    assert_vector reference.fetch('real'), real
    assert_operator report.terminationtype, :>, 0

    real_matrix, = Alglib.solve_linear(a, [[9, 4], [8, 3]])
    assert_vector [2, 1], real_matrix.first
    assert_vector [3, 1], real_matrix.last

    complex, = Alglib.solve_linear(a, complex_rhs)
    assert_vector reference.fetch('complex').map(&:last), complex
    result, report = Alglib.solve_linear(a, b)
    assert_operator report.terminationtype, :>, 0
    assert_equal 2, result.size
    reference.fetch('complex').zip(result).each { |expected, actual| assert_vector expected, actual }
    assert_equal [[3, 1], [1, 2]], a
    assert_equal [[9, Complex(2, 1)], [8, Complex(1, -3)]], b
  end

  def test_sparse_solve_and_singular_reports
    sparse = Alglib.sparse_matrix([[4, 0], [2, 3]])
    assert_kind_of Alglib::Raw::SparseMatrix, sparse
    points, report = Alglib.solve_linear(sparse, [8, 7].freeze)
    assert_vector [2.0, 1.0], points
    assert_operator report.terminationtype, :>, 0

    singular = [[1, 2], [2, 4]]
    [singular, Alglib.sparse_matrix(singular)].each do |matrix|
      value, report = Alglib.solve_linear(matrix, [1, 2])
      assert_nil value
      assert_equal(-3, report.terminationtype)
    end
  end

  def test_least_squares_accepts_rank_deficiency
    coefficients, report = Alglib.least_squares([[1, 0], [2, 0], [3, 0]], [2, 4, 6])
    assert_vector [2, 0], coefficients
    assert_operator report.terminationtype, :>, 0
    assert_equal 1, report.k
  end

  def test_linear_solver_overflow_returns_reports
    limit = Float::MAX
    cases = [
      [[[0.5]], [limit]],
      [[[0.5]], [[1, limit]]],
      [[[Complex(0.5, 0)]], [Complex(0, limit)]],
      [Alglib.sparse_matrix([[0.5]]), [limit]]
    ]
    cases.each do |matrix, rhs|
      solution, report = Alglib.solve_linear(matrix, rhs)
      assert_nil solution
      assert_equal(-8, report.terminationtype)
    end

    solution, report = Alglib.least_squares([[0.5]], [limit])
    assert_nil solution
    assert_equal(-8, report.terminationtype)

    solution, report = Alglib.least_squares([[limit, limit]], [1])
    assert_nil solution
    assert_equal(-8, report.terminationtype)

    solution, report = Alglib.solve_linear([[1]], [limit])
    assert_equal [limit], solution
    assert_equal 1, report.terminationtype
  end

  def test_svd_returns_named_parts_and_a_status
    factorization, report = Alglib.svd([[3, 0], [0, 4], [0, 0]])
    assert_true report.success?
    assert_equal [4.0, 3.0], factorization.singular_values
    assert_equal [2, 2, 2], factorization.u.map(&:size)
    assert_equal [2, 2], factorization.vt.map(&:size)

    values_only, = Alglib.svd([[3, 0], [0, 4], [0, 0]], vectors: :none)
    assert_equal factorization.singular_values, values_only.singular_values
    assert_empty values_only.u
    assert_empty values_only.vt

    full, = Alglib.svd([[3, 0], [0, 4], [0, 0]], vectors: :full)
    assert_equal [3, 3, 3], full.u.map(&:size)
  end

  def test_svd_does_not_report_unrepresentable_singular_values_as_success
    matrix = [[Float::MAX, Float::MAX]]
    result, report = Alglib.svd(matrix)
    assert_nil result
    assert_false report.success?
    assert_equal [false, nil, nil, nil], Alglib::Raw.rmatrixsvd(matrix)
  end

  def test_invalid_inputs_are_rejected
    a = [[1, 0], [0, 1]]
    assert_raise(ArgumentError) { Alglib.solve_linear(a, [1, 2, 3]) }
    assert_raise(ArgumentError) { Alglib.solve_linear(a, [[1, 2], [3]]) }
    assert_raise(ArgumentError) { Alglib.solve_linear([[1, 2, 3], [4, 5, 6]], [1, 2]) }
    assert_raise(ArgumentError) { Alglib.solve_linear(Alglib.sparse_matrix(a), [[1], [2]]) }
    assert_raise(ArgumentError) { Alglib.least_squares(a, [1, 2], threshold: -1) }
    assert_raise(ArgumentError) { Alglib.least_squares(a, [1, Float::NAN]) }
    assert_raise(ArgumentError) { Alglib.svd(a, vectors: :unknown) }
    assert_raise(ArgumentError) { Alglib.sparse_matrix([[1], [1, 2]]) }
  end

  private

  def assert_vector(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |x, y| assert_in_delta 0, (x - y).abs, 1e-10 }
  end
end
