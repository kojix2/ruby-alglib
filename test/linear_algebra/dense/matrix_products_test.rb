# frozen_string_literal: true

require_relative '../../test_helper'

class MatrixProductsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_general_matrix_products_respect_transposition_scaling_and_offsets
    a = [[:prefix, 1, 2], [:prefix, 3, 4]]
    b = [[2, 0], [1, 2]]
    c = [[:header], [:before, 1, 2, :trailing], [:before, 3, 4, :trailing]]
    assert_same c, RAW.rmatrixgemm(2, 2, 2, 2, a, 0, 1, 1, b, 0, 0, 0, -1, c, 1, 1)
    assert_equal [[:header], [:before, 9.0, 10.0, :trailing], [:before, 13.0, 12.0, :trailing]], c

    complex = [[nil, :keep]]
    i = Complex(0, 1)
    assert_same complex, RAW.cmatrixgemm(1, 1, 2, 2 * i, [[i], [1]], 0, 0, 2,
                                        [[2, i]], 0, 0, 1, 0, complex, 0, 0)
    assert_equal [[Complex(2, 0), :keep]], complex

    untouched = c.map(&:dup)
    assert_raise(ArgumentError) { RAW.rmatrixgemm(2, 2, 2, 1, a, 0, 1, 7, b, 0, 0, 0, 1, c, 1, 1) }
    assert_equal untouched, c
    assert_raise(ArgumentError) { RAW.rmatrixgemm(2, 2, 2, 1, a, 0, 2, 1, b, 0, 0, 0, 1, c, 1, 1) }
    assert_equal untouched, c
    RAW.rmatrixgemm(2, 2, 2, 0, [], 0, 0, 0, [], 0, 0, 0, 2, c, 1, 1)
    assert_equal [[:header], [:before, 18.0, 20.0, :trailing], [:before, 26.0, 24.0, :trailing]], c
  end

  def test_matrix_vector_products_use_the_selected_subvectors
    matrix = [[1, 2], [3, 4]]
    x = [:head, 2, 3]
    y = [:head, nil, nil, :tail]
    assert_same y, RAW.rmatrixmv(2, 2, matrix, 0, 0, 1, x, 1, y, 1)
    assert_equal [:head, 11.0, 16.0, :tail], y
    y = [:head, 1, 2, :tail]
    RAW.rmatrixgemv(2, 2, 2, matrix, 0, 0, 1, x, 1, -1, y, 1)
    assert_equal [:head, 21.0, 30.0, :tail], y
    RAW.rmatrixgemv(2, 2, 0, [], 0, 0, 0, [], 0, 2, y, 1)
    assert_equal [:head, 42.0, 60.0, :tail], y

    i = Complex(0, 1)
    c = [:head, nil, :tail]
    RAW.cmatrixmv(1, 2, [[i], [1]], 0, 0, 2, [2, i], 0, c, 1)
    assert_equal [:head, -i, :tail], c
    assert_raise(ArgumentError) { RAW.rmatrixmv(2, 2, matrix, 0, 0, 0, x, 2, y, 1) }
  end

  def test_symmetric_products_only_read_the_selected_triangle
    a = [[2, 3], [nil, 4]]
    x = [:before, 1, 2]
    y = [1, 1, :after]
    assert_same y, RAW.rmatrixsymv(2, 2, a, 0, 0, true, x, 1, 1, y, 0)
    assert_equal [17.0, 23.0, :after], y

    workspace = [nil, nil, :after]
    assert_in_delta 30.0, RAW.rmatrixsyvmv(2, a, 0, 0, true, x, 1, workspace), 1e-10
    assert_equal [8.0, 11.0, :after], workspace
    assert_in_delta 30.0, RAW.rmatrixsyvmv(2, a, 0, 0, true, x, 1), 1e-10
  end

  def test_rank_k_updates_fill_one_triangle_of_real_and_complex_outputs
    real = [[1, 2], [:keep, 3]]
    RAW.rmatrixsyrk(2, 1, 2, [[2], [3]], 0, 0, 0, 1, real, 0, 0, true)
    assert_equal [[9.0, 14.0], [:keep, 21.0]], real
    i = Complex(0, 1)
    hermitian = [[nil, nil], [:keep, nil]]
    RAW.cmatrixherk(2, 1, 1, [[i], [1 + i]], 0, 0, 0, 0, hermitian, 0, 0, true)
    assert_equal [[1, 1 + i], [:keep, 2]], hermitian

    RAW.cmatrixsyrk(2, 1, 1, [[i, 1 + i]], 0, 0, 2, 0, hermitian, 0, 0, true)
    assert_equal [[1, 1 - i], [:keep, 2]], hermitian
    assert_raise(ArgumentError) { RAW.cmatrixherk(2, 1, 1, [[i], [1 + i]], 0, 0, 1, 0, hermitian, 0, 0, true) }
  end
end
