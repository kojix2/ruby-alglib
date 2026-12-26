# frozen_string_literal: true

require_relative '../../test_helper'

class BidiagonalReductionTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_bidiagonal_reduction_preserves_the_original_rectangular_matrix
    original = [[4, 1], [2, -3], [0, 4]]
    [original, original.transpose].each do |matrix|
      packed = matrix.map(&:dup)
      tauq, taup = RAW.rmatrixbd(packed)
      q = RAW.rmatrixbdunpackq(packed, tauq)
      pt = RAW.rmatrixbdunpackpt(packed, taup)
      upper, diagonal, off_diagonal = RAW.rmatrixbdunpackdiagonals(packed)
      assert_equal matrix.size >= matrix.first.size, upper
      b = Array.new(matrix.size) { Array.new(matrix.first.size, 0.0) }
      diagonal.each_with_index { |value, i| b[i][i] = value }
      off_diagonal.each_with_index do |value, i|
        if upper
          b[i][i + 1] = value
        else
          b[i + 1][i] = value
        end
      end
      assert_matrix matrix, multiply(multiply(q, b), pt)
      assert_matrix identity(q.size), multiply(q.transpose, q)
      assert_matrix identity(pt.size), multiply(pt, pt.transpose)
    end
  end

  def test_packed_factors_can_multiply_targets_directly
    packed = [[4, 1], [2, -3], [0, 4]]
    tauq, taup = RAW.rmatrixbd(packed)
    q = RAW.rmatrixbdunpackq(packed, tauq)
    pt = RAW.rmatrixbdunpackpt(packed, taup)
    target_q = identity(3)
    assert_same target_q, RAW.rmatrixbdmultiplybyq(packed, tauq, target_q, true, false)
    assert_matrix q, target_q

    target_p = identity(2)
    assert_same target_p, RAW.rmatrixbdmultiplybyp(packed, taup, target_p, false, true)
    assert_matrix pt, target_p
    assert_raise(ArgumentError) { RAW.rmatrixbdmultiplybyq(packed, tauq, identity(2), true, false) }
  end

  def test_bidiagonal_svd_returns_singular_values_and_optional_accumulators
    original = [[4, 2], [0, 3]]
    seed = identity(2)
    ok, values, u, c, vt = RAW.rmatrixbdsvd([4, 3], [2], true, true, seed, seed, seed)
    assert_true ok
    assert_equal identity(2), seed
    scale = [[values[0], 0], [0, values[1]]]
    assert_matrix original, multiply(multiply(u, scale), vt)
    assert_matrix u.transpose, c
    expected = RAW.rmatrixsvd(original, 0, 0)[1]
    assert_matrix [expected], [values]
    success, lower_values, left, projection, right = RAW.rmatrixbdsvd([4, 3], [2], false)
    assert_true success
    assert_matrix [expected], [lower_values]
    assert_equal [[], [], []], [left, projection, right]
    assert_raise(ArgumentError) { RAW.rmatrixbdsvd([4, 3], [2], true, false, [[1]]) }
  end

  private

  def identity(n)
    Array.new(n) { |i| Array.new(n) { |j| i == j ? 1 : 0 } }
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
