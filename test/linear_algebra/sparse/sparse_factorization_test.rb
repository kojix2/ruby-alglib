# frozen_string_literal: true

require_relative '../../test_helper'

class SparseFactorizationTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  TOLERANCE = 1e-10

  def test_sparse_lu_factors_reconstruct_the_original_matrix
    original = [[0, 1, 2], [3, 0, 4], [1, 6, 0]]
    [0, 1, 2].each do |strategy|
      factor = RAW.sparsecreatecrsfromdense(original)
      success, row_pivots, column_pivots = RAW.sparselu(factor, strategy)
      assert_true success
      assert_equal [3, 3], [row_pivots.size, column_pivots.size]
      lower = Array.new(3) { |row| Array.new(3) { |col| row == col ? 1.0 : row > col ? factor[row, col] : 0.0 } }
      upper = Array.new(3) { |row| Array.new(3) { |col| row <= col ? factor[row, col] : 0.0 } }
      rebuilt = multiply(lower, upper)
      row_pivots.each_with_index.to_a.reverse_each { |pivot, row| rebuilt[row], rebuilt[pivot] = rebuilt[pivot], rebuilt[row] }
      column_pivots.each_with_index.to_a.reverse_each do |pivot, col|
        rebuilt.each { |row| row[col], row[pivot] = row[pivot], row[col] }
      end
      assert_matrix original, rebuilt
    end

    singular = RAW.sparsecreatecrsfromdense([[1, 2], [0, 0]])
    success, rows, columns = RAW.sparselu(singular)
    assert_false success
    assert_equal [2, 2], [rows.size, columns.size]
  end

  def test_sparse_cholesky_overwrites_the_selected_triangle
    factor = RAW.sparsecreatecrsfromdense([[4, 2], [99, 10]])
    assert_true RAW.sparsecholesky(factor, true)
    assert_matrix [[2, 1], [0, 3]], rows_of(factor)

    skyline = RAW.sparsecopytosks(RAW.sparsecreatecrsfromdense([[4, 2, 11], [9, 10, 12], [13, 14, 16]]))
    assert_kind_of RAW::SparseBuffers, RAW::SparseBuffers.new
    assert_true RAW.sparsecholeskyskyline(skyline, true, 2)
    assert_matrix [[2, 1, 11], [9, 3, 12], [13, 14, 16]], rows_of(skyline)
    assert_raise(ArgumentError) { RAW.sparsecholeskyskyline(skyline, true, 4) }

    pivoted = RAW.sparsecreatecrsfromdense([[4, 2], [99, 10]])
    success, pivots = RAW.sparsecholeskyp(pivoted, true)
    assert_true success
    assert_equal 2, pivots.size
    upper = rows_of(pivoted)
    rebuilt = multiply(upper.transpose, upper)
    pivots.each_with_index.to_a.reverse_each do |pivot, index|
      rebuilt[index], rebuilt[pivot] = rebuilt[pivot], rebuilt[index]
      rebuilt.each { |row| row[index], row[pivot] = row[pivot], row[index] }
    end
    assert_matrix [[4, 2], [2, 10]], rebuilt
  end

  def test_analysis_can_reload_the_same_pattern_in_a_different_format_and_triangle
    source = RAW.sparsecreatecrsfromdense([[4, 0], [2, 10]])
    success, analysis = RAW.sparsecholeskyanalyze(source, false, 0, -1)
    assert_true success
    assert_kind_of RAW::SparseDecompositionAnalysis, analysis
    ok, lower, diagonal, pivots = RAW.sparsecholeskyfactorize(analysis, false)
    assert_true ok
    assert_equal [1.0, 1.0], diagonal
    assert_equal [0, 1], pivots
    assert_matrix [[2, 0], [1, 3]], rows_of(lower)

    updated = RAW.sparsecopytohash(RAW.sparsecreatecrsfromdense([[9, 3], [0, 17]]))
    RAW.sparsecholeskyreload(analysis, updated, true)
    ok, upper, = RAW.sparsecholeskyfactorize(analysis, true)
    assert_true ok
    assert_matrix [[3, 1], [0, 4]], rows_of(upper)

    incomplete = RAW.sparsecreatecrsfromdense([[9, 0], [0, 17]])
    assert_raise(ArgumentError) { RAW.sparsecholeskyreload(analysis, incomplete, true) }
    wrong_order = RAW.sparsecreatecrsfromdense([[9]])
    assert_raise(ArgumentError) { RAW.sparsecholeskyreload(analysis, wrong_order, true) }
    assert_matrix [[3, 1], [0, 4]], rows_of(RAW.sparsecholeskyfactorize(analysis, true)[1])
    assert_matrix [[4, 0], [2, 10]], rows_of(source)
  end

  def test_ldlt_and_indefinite_cholesky_report_different_outcomes
    indefinite = RAW.sparsecreatecrsfromdense([[2, 0], [1, -1]])
    success, analysis = RAW.sparsecholeskyanalyze(indefinite, false, 1, -1)
    assert_true success
    ok, lower, diagonal, pivots = RAW.sparsecholeskyfactorize(analysis, false)
    assert_true ok
    assert_matrix [[1, 0], [0.5, 1]], rows_of(lower)
    assert_equal [0, 1], pivots
    assert_in_delta 2.0, diagonal[0], TOLERANCE
    assert_in_delta(-1.5, diagonal[1], TOLERANCE)

    success, analysis = RAW.sparsecholeskyanalyze(indefinite, false, 0, -1)
    assert_true success
    assert_equal [false, nil, nil, nil], RAW.sparsecholeskyfactorize(analysis, false)
    assert_equal [false, nil], RAW.sparsecholeskyp(indefinite, false)
    degenerate = RAW.sparsecreatecrsfromdense([[1, 1], [1, 0]])
    assert_equal [false, nil], RAW.sparsecholeskyanalyze(degenerate, false, 0, -1)
  end

  private

  def rows_of(matrix)
    Array.new(matrix.rows) { |row| RAW.sparsegetrow(matrix, row) }
  end

  def multiply(left, right)
    columns = right.transpose
    left.map do |row|
      columns.map { |column| row.zip(column).sum { |a, b| a * b } }
    end
  end

  def assert_matrix(expected, actual)
    assert_equal expected.map(&:size), actual.map(&:size)
    expected.each_with_index do |row, i|
      row.each_with_index do |entry, j|
        assert_in_delta entry, actual[i][j], TOLERANCE
      end
    end
  end
end
