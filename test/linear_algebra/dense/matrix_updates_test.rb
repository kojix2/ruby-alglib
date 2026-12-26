# frozen_string_literal: true

require_relative '../../test_helper'

class MatrixUpdatesTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_rank_one_inverse_updates_solve_the_modified_system
    updates = [
      [:rmatrixinvupdatesimple, [1, 0, 1.5], [[3, 1], [3.5, 4]]],
      [:rmatrixinvupdaterow, [0, [2, -1]], [[5, 0], [2, 4]]],
      [:rmatrixinvupdatecolumn, [1, [1, 3]], [[3, 2], [2, 7]]],
      [:rmatrixinvupdateuv, [[1, -2], [3, 4]], [[6, 5], [-4, -4]]]
    ]
    updates.each do |method, arguments, modified|
      inverse = [[0.4, -0.1], [-0.2, 0.3]]
      assert_same inverse, RAW.public_send(method, inverse, *arguments)
      assert_matrix [[1, 0], [0, 1]], multiply(modified, inverse)
    end
  end

  def test_failed_inverse_update_leaves_original_values
    inverse = [[0.5, 0.0], [0.0, 0.25]]
    assert_raise(ArgumentError) { RAW.rmatrixinvupdatesimple(inverse, 0, 0, -2) }
    assert_equal [[0.5, 0.0], [0.0, 0.25]], inverse
  end

  def test_cholesky_updates_preserve_the_unselected_triangle_and_reconstruct
    upper = [[4, 2], [999, 3]]
    assert_true RAW.spdmatrixcholesky(upper, true)
    assert_same upper, RAW.spdmatrixcholeskyupdateadd1(upper, true, [1, 2])
    assert_equal 999, upper[1][0]
    assert_matrix [[5, 4], [4, 7]], gram(upper, true)
    assert_same upper, RAW.spdmatrixcholeskyupdatefix(upper, true, [true, false])
    assert_matrix [[1, 0], [0, 7]], gram(upper, true)
    assert_raise(ArgumentError) { RAW.spdmatrixcholeskyupdatefix(upper, true, [1, false]) }
  end

  def test_cholesky_buffer_can_be_reused_by_both_update_methods
    lower = [[4, 999], [2, 3]]
    assert_true RAW.spdmatrixcholesky(lower, false)
    buffer = RAW::CholeskyUpdateBuffer.new
    RAW.spdmatrixcholeskyupdateadd1buf(lower, false, [1, 2], buffer)
    assert_equal 999, lower[0][1]
    assert_matrix [[5, 4], [4, 7]], gram(lower, false)
    RAW.spdmatrixcholeskyupdatefixbuf(lower, false, [false, true], buffer)
    assert_matrix [[5, 0], [0, 1]], gram(lower, false)
  end

  private

  def gram(factor, upper)
    triangle = factor.each_with_index.map do |row, i|
      row.each_with_index.map { |value, j| (upper ? i <= j : i >= j) ? value : 0 }
    end
    upper ? multiply(triangle.transpose, triangle) : multiply(triangle, triangle.transpose)
  end

  def multiply(left, right)
    columns = right.transpose
    left.map { |row| columns.map { |col| row.zip(col).sum { |a, b| a * b } } }
  end

  def assert_matrix(expected, actual)
    assert_equal expected.map(&:size), actual.map(&:size)
    expected.each_with_index do |row, i|
      row.each_with_index { |entry, j| assert_in_delta entry, actual[i][j], 1e-10 }
    end
  end
end
