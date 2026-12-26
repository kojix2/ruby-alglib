# frozen_string_literal: true

require_relative '../../test_helper'

class SparseDirectSolversTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  TOLERANCE = 1e-9

  def test_general_solver_and_reused_lu_factor
    entries = [[0, 2, 0], [3, 0, 4], [0, 1, 1]]
    matrix = RAW.sparsecreatecrsfromdense(entries)
    expected = [1, -2, 3]
    rhs = [-4, 15, 1]
    reference = RReference.evaluate('as.numeric(solve(a, b))', a: entries, b: rhs)
    solution, report = RAW.sparsesolve(matrix, [*rhs, :unused])
    assert_solution expected, solution, report
    assert_vector reference, solution
    assert_vector rhs, RAW.sparsemv(matrix, solution)
    assert_solution expected, *RAW.sparsesolve(matrix, rhs, 20)

    factor = RAW.sparsecopy(matrix)
    success, rows, columns = RAW.sparselu(factor)
    assert_true success
    assert_solution expected, *RAW.sparselusolve(factor, rows, columns, rhs)
    second_rhs = RAW.sparsemv(matrix, [3, 1, -1])
    assert_solution [3, 1, -1], *RAW.sparselusolve(factor, rows, columns, second_rhs)
    assert_raise(ArgumentError) { RAW.sparselusolve(factor, [], columns, rhs) }
    assert_raise(RuntimeError) { RAW.sparselusolve(factor, [3, 1, 2], columns, rhs) }
  end

  def test_positive_definite_solvers_accept_selected_triangles_and_factors
    matrix = RAW.sparsecreatecrsfromdense([[4, 2], [999, 10]])
    skyline = RAW.sparsecopytosks(matrix)
    rhs = [0, -18]
    assert_solution [1, -2], *RAW.sparsespdsolve(matrix, true, rhs)
    assert_solution [1, -2], *RAW.sparsespdsolvesks(skyline, true, rhs)
    assert_equal 999.0, skyline[1, 0]

    upper_factor = RAW.sparsecopy(matrix)
    assert_true RAW.sparsecholesky(upper_factor, true)
    assert_solution [1, -2], *RAW.sparsespdcholeskysolve(upper_factor, true, rhs)
    lower_factor = RAW.sparsecopytransposecrs(upper_factor)
    assert_solution [1, -2], *RAW.sparsespdcholeskysolve(lower_factor, false, rhs)
  end

  def test_rank_deficient_regularized_least_squares
    matrix = RAW.sparsecreatecrsfromdense([[1, 0], [1, 0], [0, 0]])
    # The first coefficient minimizes 2*(x - 3)**2 + x**2.
    assert_solution [2, 0], *RAW.sparsesolvelsreg(matrix, [3, 3, 1], 1.0)
    assert_solution [2, 0], *RAW.sparsesolvelsreg(matrix, [3, 3, 1], 1.0, 11)
    assert_raise(ArgumentError) { RAW.sparsesolvelsreg(matrix, [3, 3], 1.0) }
    assert_raise(RuntimeError) { RAW.sparsesolvelsreg(matrix, [3, 3, 1], -1.0) }
  end

  def test_singular_and_uninitialized_inputs_are_distinguished
    singular = RAW.sparsecreatecrsfromdense([[1, 2], [0, 0]])
    x, report = RAW.sparsesolve(singular, [1, 2], 20)
    assert_equal [0.0, 0.0], x
    assert_equal(-3, report.terminationtype)

    success, rows, columns = RAW.sparselu(singular)
    assert_false success
    x, report = RAW.sparselusolve(singular, rows, columns, [1, 2])
    assert_equal [0.0, 0.0], x
    assert_equal(-3, report.terminationtype)

    uninitialized = RAW.sparsecreatecrs(2, 2, [1, 1])
    assert_raise(RuntimeError) { RAW.sparselusolve(uninitialized, [0, 1], [0, 1], [1, 2]) }
  end

  private

  def assert_solution(expected, actual, report)
    assert_kind_of RAW::SparseSolverReport, report
    assert_operator report.terminationtype, :>, 0
    assert_kind_of Integer, report.iterationscount
    assert_kind_of Integer, report.nmv
    assert_kind_of Float, report.r2
    assert_vector expected, actual
  end

  def assert_vector(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |value, got| assert_in_delta value, got, TOLERANCE }
  end
end
