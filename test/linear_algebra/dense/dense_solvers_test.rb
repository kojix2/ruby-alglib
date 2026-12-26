# frozen_string_literal: true

require_relative '../../test_helper'

class DenseSolversTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_real_and_complex_general_lu_and_mixed_solvers
    matrix_cases.each do |prefix, a, expected, solutions|
      b = multiply(a, expected)
      many = solutions.transpose.map { |column| multiply(a, column) }.transpose
      lu = a.map(&:dup)
      pivots = RAW.public_send(:"#{prefix}matrixlu", lu)

      reference = RReference.evaluate('list(one = solve(a, b), many = solve(a, many))', a: a, b: b, many: many)
      answer, report = RAW.public_send(:"#{prefix}matrixsolve", a, b)
      assert_solution expected, answer, report
      assert_vector reference.fetch('one'), answer

      answers, report = RAW.public_send(:"#{prefix}matrixsolvem", a, many, false)
      assert_matrix_solution solutions, answers, report
      assert_matrix reference.fetch('many'), answers
      assert_solution expected, *RAW.public_send(:"#{prefix}matrixlusolve", lu, pivots, b)
      assert_matrix_solution solutions, *RAW.public_send(:"#{prefix}matrixlusolvem", lu, pivots, many)
      assert_solution expected, *RAW.public_send(:"#{prefix}matrixmixedsolve", a, lu, pivots, b)
      assert_matrix_solution solutions, *RAW.public_send(:"#{prefix}matrixmixedsolvem", a, lu, pivots, many)

      assert_vector_fast expected, b, :"#{prefix}matrixsolvefast", a
      assert_matrix_fast solutions, many, :"#{prefix}matrixsolvemfast", a
      assert_vector_fast expected, b, :"#{prefix}matrixlusolvefast", lu, pivots
      assert_matrix_fast solutions, many, :"#{prefix}matrixlusolvemfast", lu, pivots
    end
  end

  def test_positive_definite_systems_and_reusable_cholesky_factors
    [[:spd, 1], [:hpd, Complex(1, 1)]].each do |prefix, off_diagonal|
      full = [[4, off_diagonal], [off_diagonal.conj, 5]]
      triangle = [[4, off_diagonal], [99, 5]]
      expected = [2, -1]
      solutions = [[2, 3], [-1, 1]]
      b = multiply(full, expected)
      many = solutions.transpose.map { |column| multiply(full, column) }.transpose

      assert_solution expected, *RAW.public_send(:"#{prefix}matrixsolve", triangle, true, b)
      assert_matrix_solution solutions, *RAW.public_send(:"#{prefix}matrixsolvem", triangle, true, many)
      assert_vector_fast expected, b, :"#{prefix}matrixsolvefast", triangle, true
      assert_matrix_fast solutions, many, :"#{prefix}matrixsolvemfast", triangle, true

      factor = triangle.map(&:dup)
      assert_true RAW.public_send(:"#{prefix}matrixcholesky", factor, true)
      assert_solution expected, *RAW.public_send(:"#{prefix}matrixcholeskysolve", factor, true, b)
      assert_matrix_solution solutions, *RAW.public_send(:"#{prefix}matrixcholeskysolvem", factor, true, many)
      assert_vector_fast expected, b, :"#{prefix}matrixcholeskysolvefast", factor, true
      assert_matrix_fast solutions, many, :"#{prefix}matrixcholeskysolvemfast", factor, true
    end
  end

  def test_fast_solvers_preserve_values_outside_the_requested_region
    a = [[2, 0, :unused], [0, 3, :unused], [:unused]]
    b = [8, 12, :preserve]
    assert_true RAW.rmatrixsolvefast(a, b, 2)
    assert_equal [4.0, 4.0, :preserve], b
    many = [[8, :preserve], [12, :preserve], [:preserve_row]]
    assert_true RAW.rmatrixsolvemfast(a, many, 2, 1)
    assert_equal [[4.0, :preserve], [4.0, :preserve], [:preserve_row]], many

    assert_raise(FrozenError) { RAW.rmatrixsolvefast(a, [8, 12].freeze, 2) }
    assert_raise(ArgumentError) { RAW.rmatrixsolve([[1, 0, 9], [0, 1, 8]], [1, 2]) }
    assert_raise(ArgumentError) { RAW.rmatrixlusolve([[1, 0], [0, 1]], [0, 2], [1, 2]) }
  end

  def test_singular_square_solvers_and_rank_deficient_least_squares
    singular = [[2, 4], [1, 2]]
    answer, report = RAW.rmatrixsolve(singular, [1, 2])
    assert_equal(-3, report.terminationtype)
    assert_equal [0.0, 0.0], answer
    rhs = [1, 2]
    assert_false RAW.rmatrixsolvefast(singular, rhs)
    assert_equal [0.0, 0.0], rhs

    a = [[2, 0], [4, 0], [6, 0]]
    x, ls = RAW.rmatrixsolvels(a, [2, 4, 6], 0.0)
    assert_kind_of RAW::DenseLeastSquaresReport, ls
    assert_operator ls.terminationtype, :>, 0
    assert_equal [2, 1], [ls.n, ls.k]
    assert_operator ls.r2, :>=, 0.0
    assert_vector [1, 0], x
    kernel = ls.cx.transpose.fetch(0)
    assert_in_delta 1.0, kernel[1].abs, 1e-10
    assert_vector [0, 0, 0], multiply(a, kernel)
    assert_raise(ArgumentError) { RAW.rmatrixsolvels(a, [1]) }
  end

  private

  def matrix_cases
    [
      [:r, [[4, 1], [2, 5]], [2, -1], [[2, 3], [-1, 1]]],
      [:c, [[Complex(2, 1), 3], [Complex(1, -1), 4]],
       [Complex(1, 2), Complex(-2, 1)], [[Complex(1, 2), 3], [Complex(-2, 1), Complex(1, 1)]]]
    ]
  end

  def multiply(matrix, values)
    matrix.map { |row| row.zip(values).sum { |a, b| a * b } }
  end

  def assert_solution(expected, values, report)
    assert_report report
    assert_vector expected, values
  end

  def assert_matrix_solution(expected, values, report)
    assert_report report
    assert_matrix expected, values
  end

  def assert_report(report)
    assert_kind_of RAW::DenseSolverReport, report
    assert_operator report.terminationtype, :>, 0
    assert_operator report.r1, :>, 0.0
    assert_operator report.rinf, :>, 0.0
  end

  def assert_vector(expected, actual)
    assert_equal expected.length, actual.length
    expected.zip(actual).each { |value, got| assert_in_delta 0.0, (value - got).abs, 1e-10 }
  end

  def assert_matrix(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |row, got| assert_vector row, got }
  end

  def assert_vector_fast(expected, original, method, *args)
    values = original.dup
    assert_true RAW.public_send(method, *args, values)
    assert_vector expected, values
  end

  def assert_matrix_fast(expected, original, method, *args)
    values = original.map(&:dup)
    assert_true RAW.public_send(method, *args, values)
    assert_matrix expected, values
  end
end
