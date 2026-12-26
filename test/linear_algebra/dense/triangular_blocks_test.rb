# frozen_string_literal: true

require_relative '../../test_helper'

class TriangularBlocksTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_triangular_vector_solve_uses_offsets_and_supports_unit_diagonals
    input = [[:unused], [:before, 2, 3], [:before, nil, 4]]
    rhs = [:before, 8, 8, :after]
    assert_same rhs, RAW.rmatrixtrsv(2, input, 1, 1, true, false, 0, rhs, 1)
    assert_equal [:before, 1.0, 2.0, :after], rhs
    transpose_rhs = [2, 11]
    RAW.rmatrixtrsv(2, input, 1, 1, true, false, 1, transpose_rhs, 0)
    assert_equal [1.0, 2.0], transpose_rhs

    rhs = [3, 2]
    RAW.rmatrixtrsv(2, [[nil, 1], [nil, nil]], 0, 0, true, true, 0, rhs, 0)
    assert_equal [1.0, 2.0], rhs
    assert_raise(ArgumentError) { RAW.rmatrixtrsv(2, [[0, 1], [nil, 4]], 0, 0, true, false, 0, rhs, 0) }
    assert_equal [1.0, 2.0], rhs
  end

  def test_real_triangular_solve_from_left_and_right
    input = [[2, 3], [nil, 4]]
    left = [[11, 16, :keep], [12, 16, :keep], [:keep]]
    assert_same left, RAW.rmatrixlefttrsm(2, 2, input, 0, 0, true, false, 0, left, 0, 0)
    assert_equal [[1.0, 2.0, :keep], [3.0, 4.0, :keep], [:keep]], left

    right = [[:keep, 2, 11], [:keep, 6, 25]]
    assert_same right, RAW.rmatrixrighttrsm(2, 2, input, 0, 0, true, false, 0, right, 0, 1)
    assert_equal [[:keep, 1.0, 2.0], [:keep, 3.0, 4.0]], right
  end

  def test_complex_triangular_solve_supports_conjugate_transpose
    i = Complex(0, 1)
    input = [[2, i], [nil, 4]]
    left = [[2, 4], [12 - i, 16 - 2 * i]]
    RAW.cmatrixlefttrsm(2, 2, input, 0, 0, true, false, 2, left, 0, 0)
    assert_equal [[1, 2], [3, 4]], left

    right = [[2 - 2 * i, 8], [6 - 4 * i, 16]]
    RAW.cmatrixrighttrsm(2, 2, input, 0, 0, true, false, 2, right, 0, 0)
    assert_equal [[1, 2], [3, 4]], right
    assert_raise(ArgumentError) { RAW.cmatrixrighttrsm(2, 2, input, 0, 0, true, false, 3, right, 0, 0) }
  end
end
