# frozen_string_literal: true

require_relative '../../test_helper'

class MatrixBlocksTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_copy_and_transpose_use_offsets_and_keep_surrounding_values
    source = [[:prefix, :pad, :pad], [:prefix, 1, 2], [:prefix, 3, 4]]
    destination = [[:outside], [:x, nil, nil, :tail], [:y, nil, nil, :tail]]
    assert_same destination, RAW.rmatrixcopy(2, 2, source, 1, 1, destination, 1, 1)
    assert_equal [[:outside], [:x, 1.0, 2.0, :tail], [:y, 3.0, 4.0, :tail]], destination
    assert_same destination, RAW.rmatrixtranspose(2, 2, source, 1, 1, destination, 1, 1)
    assert_equal [[:outside], [:x, 1.0, 3.0, :tail], [:y, 2.0, 4.0, :tail]], destination

    complex = [[Complex(1, 2), Complex(3, 4)]]
    padded = [[nil, :ignored], [nil, :ignored]]
    RAW.cmatrixcopy(1, 1, complex, 0, 1, padded, 0, 0)
    assert_equal Complex(3, 4), padded[0][0]
    RAW.cmatrixtranspose(1, 2, complex, 0, 0, padded, 0, 0)
    assert_equal [[Complex(1, 2), :ignored], [Complex(3, 4), :ignored]], padded
  end

  def test_overlapping_copies_work_and_bad_offsets_leave_the_target_unchanged
    vector = [1, 2, 3, :tail]
    assert_same vector, RAW.rvectorcopy(2, vector, 0, vector, 1)
    assert_equal [1, 1.0, 2.0, :tail], vector
    matrix = [[1, 2, 3]]
    RAW.rmatrixcopy(1, 2, matrix, 0, 0, matrix, 0, 1)
    assert_equal [[1, 1.0, 2.0]], matrix
    assert_raise(ArgumentError) { RAW.rmatrixcopy(1, 2, matrix, 0, 0, matrix, 0, 2) }
    assert_raise(ArgumentError) { RAW.rmatrixtranspose(1, 2, matrix, -1, 0, matrix, 0, 0) }
    assert_raise(ArgumentError) { RAW.rvectorcopy(2, vector, 0, vector, -1) }
    assert_equal [[1, 1.0, 2.0]], matrix
    assert_equal [1, 1.0, 2.0, :tail], vector
  end

  def test_scaled_copy_ignores_inactive_operands
    target = [[nil, nil, :outside]]
    assert_same target, RAW.rmatrixgencopy(1, 2, 2, [[2, 3]], 0, 0, 0, target, 0, 0)
    assert_equal [[4.0, 6.0, :outside]], target
    RAW.rmatrixgencopy(1, 2, 0, [], 0, 0, -1, target, 0, 0)
    assert_equal [[-4.0, -6.0, :outside]], target
    RAW.rmatrixgencopy(1, 2, 2, [[2, 3]], 0, 0, -1, target, 0, 0)
    assert_equal [[8.0, 12.0, :outside]], target
  end

  def test_rank_one_updates_cover_real_and_complex_vectors
    matrix = [[:outside, 2, 3, :outside], [:outside, 4, 5, :outside]]
    RAW.rmatrixrank1(2, 2, matrix, 0, 1, [:prefix, 1, 2], 1, [3, 4], 0)
    assert_equal [[:outside, 5.0, 7.0, :outside], [:outside, 10.0, 13.0, :outside]], matrix
    RAW.rmatrixger(2, 2, matrix, 0, 1, -1, [1, 2], 0, [:prefix, 3, 4], 1)
    assert_equal [[:outside, 2.0, 3.0, :outside], [:outside, 4.0, 5.0, :outside]], matrix

    complex = [[0, 0]]
    scalar = Complex(1, 2)
    RAW.cmatrixrank1(1, 2, complex, 0, 0, [scalar], 0, [Complex(3, 1), 2], 0)
    assert_equal [[scalar * Complex(3, 1), scalar * 2]], complex
    assert_raise(ArgumentError) { RAW.rmatrixrank1(1, 2, matrix, 0, 1, [], 0, [3, 4], 0) }
  end

  def test_enforcing_symmetry_only_requires_values_in_the_selected_triangle
    upper = [[4, 2, 3], [nil, 5, 7], [nil, nil, 6]]
    assert_same upper, RAW.rmatrixenforcesymmetricity(upper, true)
    assert_equal [[4, 2, 3], [2, 5, 7], [3, 7, 6]], upper

    lower = [[4, nil, :outside], [2, 5, :outside], [:outside, :outside, :outside]]
    RAW.rmatrixenforcesymmetricity(lower, false, 2)
    assert_equal [[4, 2, :outside], [2, 5, :outside], [:outside, :outside, :outside]], lower
  end
end
