# frozen_string_literal: true

require_relative '../../test_helper'

class SingularValuesTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_economy_svd_reconstructs_the_original_matrix
    original = [[3, 0], [0, 4], [0, 0]]
    success, values, u, vt = RAW.rmatrixsvd(original)
    assert_true success
    assert_equal [4.0, 3.0], values
    assert_equal [2, 2, 2], u.map(&:size)
    assert_equal [2, 2], vt.map(&:size)
    original.each_with_index do |row, i|
      row.each_with_index do |entry, j|
        reconstructed = values.each_index.sum { |k| u[i][k] * values[k] * vt[k][j] }
        assert_in_delta entry, reconstructed, 1e-10
      end
    end
  end

  def test_rectangular_singular_values_match_r
    matrix = [[2, 1], [3, -1], [0, 2], [4, 3]]
    reference = RReference.evaluate('svd(a, nu = 0, nv = 0)$d', a: matrix)
    success, singular_values = RAW.rmatrixsvd(matrix, 0, 0, 0)
    assert_true success
    assert_equal reference.size, singular_values.size
    reference.zip(singular_values).each { |expected, actual| assert_in_delta expected, actual, 1e-10 }
  end

  def test_svd_can_return_only_values_or_full_bases
    original = [[3, 0, 0], [0, 4, 0]]
    assert_equal [true, [4.0, 3.0], [], []], RAW.rmatrixsvd(original, 0, 0, 0)
    success, values, u, vt = RAW.rmatrixsvd(original, 2, 2, 1)
    assert_true success
    assert_equal [4.0, 3.0], values
    assert_equal [2, 2], u.map(&:size)
    assert_equal [3, 3, 3], vt.map(&:size)
    assert_raise(ArgumentError) { RAW.rmatrixsvd(original, 3) }
  end
end
