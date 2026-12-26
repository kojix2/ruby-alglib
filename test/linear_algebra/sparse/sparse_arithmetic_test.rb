# frozen_string_literal: true

require_relative '../../test_helper'

class SparseArithmeticTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  RECTANGULAR = [[1, 0, 2], [0, 3, 4]].freeze

  def setup
    @matrix = RAW.sparsecreatecrsfromdense(RECTANGULAR)
  end

  def test_sparse_vector_products_use_the_correct_dimensions
    assert_equal [7.0, 18.0], RAW.sparsemv(@matrix, [1, 2, 3, :unused])
    assert_equal [1.0, 6.0, 10.0], RAW.sparsemtv(@matrix, [1, 2, :unused])
    square = RAW.sparsecreatecrsfromdense([[1, 2], [3, 4]])
    assert_equal [[5.0, 11.0], [7.0, 10.0]], RAW.sparsemv2(square, [1, 2])
    assert_raise(ArgumentError) { RAW.sparsemv(@matrix, [1, 2]) }
    assert_raise(RuntimeError) { RAW.sparsemv(RAW.sparsecreate(1, 1), [1]) }
  end

  def test_generalized_vector_product_updates_only_the_selected_elements
    input = [:prefix, 1, 2, 3, :suffix]
    output = [:prefix, 5, 6, :suffix]
    assert_same output, RAW.sparsegemv(@matrix, 2.0, 0, input, 1, -1.0, output, 1)
    assert_equal [:prefix, 9.0, 30.0, :suffix], output
    assert_equal [:prefix, 1, 2, 3, :suffix], input

    transposed = [:prefix, nil, nil, nil, :suffix]
    RAW.sparsegemv(@matrix, 1.0, 1, [0, 1, 2], 1, 0.0, transposed, 1)
    assert_equal [:prefix, 1.0, 6.0, 10.0, :suffix], transposed
    RAW.sparsegemv(@matrix, 0.0, 1, [nil, nil], 0, 2.0, transposed, 1)
    assert_equal [:prefix, 2.0, 12.0, 20.0, :suffix], transposed

    previous = output.dup
    assert_raise(ArgumentError) { RAW.sparsegemv(@matrix, 1.0, 0, input, 3, 1.0, output, 1) }
    assert_raise(ArgumentError) { RAW.sparsegemv(@matrix, 1.0, 0, input, 1, 1.0, output, -1) }
    assert_raise(ArgumentError) { RAW.sparsegemv(@matrix, 1.0, 0, input, 1, 1.0, output, 3) }
    assert_equal previous, output
  end

  def test_sparse_dense_matrix_products_support_transposition_and_column_prefixes
    assert_equal [[11.0, 14.0], [29.0, 36.0]], RAW.sparsemm(@matrix, [[1, 2], [3, 4], [5, 6]])
    assert_equal [[1.0], [9.0], [14.0]], RAW.sparsemtm(@matrix, [[1, 2], [3, 4]], 1)
    square = RAW.sparsecreatecrsfromdense([[1, 2], [3, 4]])
    assert_equal [[[7.0, 10.0], [15.0, 22.0]], [[10.0, 14.0], [14.0, 20.0]]],
                 RAW.sparsemm2(square, [[1, 2], [3, 4]])
  end

  def test_symmetric_and_triangular_products_only_use_the_designated_triangle
    upper = RAW.sparsecreatecrsfromdense([[2, 3], [999, 4]])
    assert_equal [8.0, 11.0], RAW.sparsesmv(upper, true, [1, 2])
    assert_equal 30.0, RAW.sparsevsmv(upper, true, [1, 2])
    assert_equal [[11.0, 16.0], [15.0, 22.0]], RAW.sparsesmm(upper, true, [[1, 2], [3, 4]])
    assert_equal [8.0, 8.0], RAW.sparsetrmv(upper, true, false, 0, [1, 2])
    assert_equal [2.0, 11.0], RAW.sparsetrmv(upper, true, false, 1, [1, 2])
    assert_equal [7.0, 2.0], RAW.sparsetrmv(upper, true, true, 0, [1, 2])

    rhs = [2, 11, :tail]
    assert_same rhs, RAW.sparsetrsv(upper, true, false, 1, rhs)
    assert_equal [1.0, 2.0, :tail], rhs
    singular = RAW.sparsecreatecrsfromdense([[0, 1], [0, 4]])
    assert_raise(ArgumentError) { RAW.sparsetrsv(singular, true, false, 0, [3, 2]) }
    assert_equal [1.0, 2.0], RAW.sparsetrsv(singular, true, true, 0, [3, 2])
  end

  def test_scaling_rows_and_columns_mutates_the_matrix
    copy = RAW.sparsecopy(@matrix)
    RAW.sparsemultiplycolsby(copy, [2, 3, 4])
    assert_equal [[2.0, 0.0, 8.0], [0.0, 9.0, 16.0]], rows_of(copy)
    RAW.sparsemultiplyrowsby(copy, [5, 6])
    expected = [[10.0, 0.0, 40.0], [0.0, 54.0, 96.0]]
    assert_equal expected, rows_of(copy)
    RAW.sparsemultiplyrowscolsby(@matrix, [5, 6], [2, 3, 4])
    assert_equal expected, rows_of(@matrix)

    row_scales, column_scales = RAW.sparsescale(@matrix, 1, true, true, true)
    assert_equal [2, 3], [row_scales.size, column_scales.size]
    assert (row_scales + column_scales).all?(&:positive?)
    expected.each_with_index do |row, i|
      row.each_with_index do |value, j|
        assert_in_delta value, row_scales[i] * @matrix[i, j] * column_scales[j], 1e-10
      end
    end
  end

  private

  def rows_of(matrix)
    Array.new(matrix.rows) { |row| RAW.sparsegetrow(matrix, row) }
  end
end
