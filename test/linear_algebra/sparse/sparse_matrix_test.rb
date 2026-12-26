# frozen_string_literal: true

require_relative '../../test_helper'

class SparseMatrixTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  DENSE = [[4, 0, 7], [2, 5, 0], [0, 0, 6]].freeze

  def test_hash_creation_access_and_reuse
    matrix = RAW.sparsecreate(3, 3)
    assert_kind_of RAW::SparseMatrix, matrix
    assert_equal [3, 3], [matrix.rows, matrix.columns]
    assert_equal [3, 3], [RAW.sparsegetnrows(matrix), RAW.sparsegetncols(matrix)]
    assert_true RAW.sparseishash(matrix)
    assert_equal 0, RAW.sparsegetmatrixtype(matrix)
    matrix[1, 1] = 5
    RAW.sparseset(matrix, 0, 2, 8)
    RAW.sparseadd(matrix, 0, 2, -1)
    assert_equal 7.0, matrix[0, 2]
    assert_equal 7.0, RAW.sparseget(matrix, 0, 2)
    assert_true RAW.sparseexists(matrix, 0, 2)
    assert_false RAW.sparseexists(matrix, 2, 0)
    assert_true RAW.sparserewriteexisting(matrix, 1, 1, 4)
    assert_false RAW.sparserewriteexisting(matrix, 2, 0, 4)
    assert_equal 4.0, RAW.sparsegetdiagonal(matrix, 1)
    assert_equal 1, RAW.sparsegetuppercount(matrix)
    assert_equal 0, RAW.sparsegetlowercount(matrix)
    assert_equal [[0, 2, 7.0], [1, 1, 4.0]], RAW.sparseenumerate(matrix).sort

    RAW.sparseresizematrix(matrix)
    assert_equal 7.0, matrix[0, 2]
    RAW.sparsecreatebuf(1, 2, matrix, 2)
    assert_equal [1, 2], [matrix.rows, matrix.columns]
    assert_empty RAW.sparseenumerate(matrix)

    other = RAW.sparsecreate(2, 1, 3)
    other[1, 0] = 9
    RAW.sparseswap(matrix, other)
    assert_equal [2, 1, 9.0], [matrix.rows, matrix.columns, matrix[1, 0]]
    assert_equal [1, 2], [other.rows, other.columns]
    RAW.sparsefree(matrix)
    assert_equal [0, 0], [matrix.rows, matrix.columns]
    RAW.sparsecreatebuf(1, 1, matrix)
    assert_equal 0.0, matrix[0, 0]
  end

  def test_crs_builders_keep_explicit_storage_and_dense_prefixes
    matrix = RAW.sparsecreatecrs(2, 3, [1, 2])
    assert_raise(RuntimeError) { RAW.sparseenumerate(matrix) }
    assert_raise(RuntimeError) { RAW.sparsegetdiagonal(matrix, 0) }
    assert_raise(RuntimeError) { RAW.sparsegetrow(matrix, 0) }
    assert_raise(RuntimeError) { RAW.sparsegetcompressedrow(matrix, 0) }
    [[0, 2, 6], [1, 0, 2], [1, 2, 0]].each { |i, j, value| matrix[i, j] = value }
    assert_true RAW.sparseiscrs(matrix)
    assert_equal 1, RAW.sparsegetmatrixtype(matrix)
    assert_equal [[0, 2], [2.0, 0.0]], RAW.sparsegetcompressedrow(matrix, 1)
    assert_equal [2.0, 0.0, 0.0], RAW.sparsegetrow(matrix, 1)
    assert_equal [[0, 2, 6.0], [1, 0, 2.0], [1, 2, 0.0]], RAW.sparseenumerate(matrix)

    assert_raise(ArgumentError) { RAW.sparsecreatecrsbuf(2, 3, [1, -1], matrix) }
    assert_equal 6.0, matrix[0, 2]
    RAW.sparsecreatecrsbuf(1, 1, [1], matrix)
    matrix[0, 0] = 8
    assert_equal [[0], [8.0]], RAW.sparsegetcompressedrow(matrix, 0)

    assert_matrix DENSE, RAW.sparsecreatecrsfromdense(DENSE)
    assert_matrix [[4, 0], [2, 5]], RAW.sparsecreatecrsfromdense(DENSE, 2, 2)
    RAW.sparsecreatecrsfromdensebuf(DENSE, matrix, 2, 2)
    assert_matrix [[4, 0], [2, 5]], matrix
    assert_matrix DENSE, RAW.sparsecreatecrsfromdensev([*DENSE.flatten, :tail], 3, 3)
    RAW.sparsecreatecrsfromdensevbuf([1, 2, 3, 4], 2, 2, matrix)
    assert_matrix [[1, 2], [3, 4]], matrix
    assert_raise(ArgumentError) { RAW.sparsecreatecrsfromdensev([1], 2, 2) }
  end

  def test_crs_rows_and_ranges_can_build_a_matrix_incrementally
    matrix = RAW.sparsecreatecrsempty(3)
    assert_equal [0, 3], [matrix.rows, matrix.columns]
    RAW.sparseappendcompressedrow(matrix, [2, 0, 2], [5, 4, 2])
    RAW.sparseappendemptyrow(matrix)
    RAW.sparseappendelement(matrix, 0, 2)
    RAW.sparseappendelement(matrix, 1, 5)
    assert_matrix DENSE.first(2), matrix

    last = RAW::SparseMatrix.new
    RAW.sparsecreatecrsfromcrsrangebuf(RAW.sparsecreatecrsfromdense(DENSE), 2, 3, last)
    assert_matrix [DENSE.last], last
    RAW.sparseappendmatrix(matrix, last)
    assert_matrix DENSE, matrix
    assert_raise(ArgumentError) { RAW.sparseappendmatrix(matrix, matrix) }

    RAW.sparsecreatecrsemptybuf(3, last)
    RAW.sparseappendcompressedrow(last, [1, :tail], [4, :tail], 1)
    assert_matrix [[0, 4, 0]], last
    assert_raise(ArgumentError) { RAW.sparseappendcompressedrow(last, [1, 2], [4]) }
  end

  def test_skyline_builders_and_transpose_preserve_values
    matrix = RAW.sparsecreatesks(2, 2, [0, 1], [0, 1])
    assert_true RAW.sparseissks(matrix)
    assert_equal 2, RAW.sparsegetmatrixtype(matrix)
    matrix[1, 0] = 6
    matrix[0, 1] = 2
    RAW.sparsetransposesks(matrix)
    assert_matrix [[0, 6], [2, 0]], matrix

    RAW.sparsecreatesksbuf(2, 2, [0, 0], [0, 0], matrix)
    assert_matrix [[0, 0], [0, 0]], matrix
    band = RAW.sparsecreatesksband(3, 3, 1)
    band[0, 1] = 8
    assert_equal 8.0, band[0, 1]
    assert_false RAW.sparseexists(band, 0, 2)
    RAW.sparsecreatesksbandbuf(3, 3, 2, matrix)
    matrix[0, 2] = 7
    assert_equal 7.0, matrix[0, 2]
  end

  def test_copies_and_conversions_do_not_change_the_source
    source = RAW.sparsecreatecrsfromdense(DENSE)
    copy = RAW.sparsecopy(source)
    assert_matrix DENSE, copy
    assert_true RAW.sparserewriteexisting(copy, 0, 0, 8)
    assert_equal 4.0, source[0, 0]
    RAW.sparsecopybuf(source, copy)
    assert_matrix DENSE, copy
    assert_raise(ArgumentError) { RAW.sparsecopybuf(source, source) }

    formats = {hash: :sparseishash, crs: :sparseiscrs, sks: :sparseissks}
    formats.each do |format, predicate|
      copy = RAW.public_send(:"sparsecopyto#{format}", source)
      assert_true RAW.public_send(predicate, copy)
      assert_matrix DENSE, copy
      RAW.public_send(:"sparsecopyto#{format}buf", source, copy)
      assert_true RAW.public_send(predicate, copy)
      assert_matrix DENSE, copy
      RAW.public_send(:"sparseconvertto#{format}", copy)
      assert_matrix DENSE, copy
    end

    RAW.sparsecopytobuf(source, 0, copy)
    assert_true RAW.sparseishash(copy)
    RAW.sparseconvertto(copy, 1)
    assert_true RAW.sparseiscrs(copy)
    assert_matrix DENSE, copy
    assert_true RAW.sparseiscrs(source)
  end

  def test_crs_transposition_and_symmetric_permutation
    source = RAW.sparsecreatecrsfromdense(DENSE)
    copy = RAW.sparsecopytransposecrs(source)
    assert_matrix DENSE.transpose, copy
    RAW.sparsecopytransposecrsbuf(source, copy)
    assert_matrix DENSE.transpose, copy
    RAW.sparsecopytransposecrsxbuf(source, 1, copy)
    assert_matrix [[4, 0, 0], [0, 5, 0], [7, 0, 6]], copy
    RAW.sparsetransposecrs(source)
    assert_matrix DENSE.transpose, source

    source = RAW.sparsecreatecrsfromdense(DENSE)
    permutation = [2, 1, 0]
    upper = [[6, 0, 7], [0, 5, 0], [0, 0, 4]]
    assert_matrix upper, RAW.sparsesymmpermtbl(source, true, permutation)
    assert_matrix upper.transpose, RAW.sparsesymmpermtbltranspose(source, true, permutation)
    RAW.sparsesymmpermtblbuf(source, true, permutation, copy)
    assert_matrix upper, copy
    RAW.sparsesymmpermtbltransposebuf(source, true, permutation, copy)
    assert_matrix upper.transpose, copy
    assert_raise(ArgumentError) { RAW.sparsesymmpermtbl(source, true, [0, 1, 1]) }
  end

  def test_merge_and_gather_use_the_union_of_two_sparsity_patterns
    left = RAW.sparsecreatecrsfromdense([[0, 3], [0, 4]])
    right = RAW.sparsecreatecrsfromdense([[1, 0], [0, 2]])
    target = RAW::SparseMatrix.new
    RAW.sparsemergepatterns(left, right, target)
    assert_equal [[0, 1], [0.0, 0.0]], RAW.sparsegetcompressedrow(target, 0)
    assert_true RAW.sparsetrygatherclear(target, left)
    assert_matrix [[0, 3], [0, 4]], target
    assert_true RAW.sparsetrygatherclear(target, right)
    assert_matrix [[1, 0], [0, 2]], target
    assert_false RAW.sparsetrygatherclear(left, right)
  end

  private

  def assert_matrix(expected, matrix)
    assert_equal [expected.size, expected.first.size], [matrix.rows, matrix.columns]
    assert_equal expected, Array.new(matrix.rows) { |i| Array.new(matrix.columns) { |j| matrix[i, j] } }
  end
end
