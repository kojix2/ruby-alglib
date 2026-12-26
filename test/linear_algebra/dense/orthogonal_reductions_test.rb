# frozen_string_literal: true

require_relative '../../test_helper'

class OrthogonalReductionsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_qr_reconstructs_rectangular_real_and_complex_matrices
    examples.each do |prefix, original|
      packed = original.map(&:dup)
      tau = RAW.public_send(:"#{prefix}matrixqr", packed)
      assert_equal 2, tau.length
      q = RAW.public_send(:"#{prefix}matrixqrunpackq", packed, tau)
      r = RAW.public_send(:"#{prefix}matrixqrunpackr", packed)
      assert_matrix original, multiply(q, r)
      assert_matrix identity(3), multiply(adjoint(q), q)
      assert_in_delta 0.0, r[1][0].abs, 1e-10
      assert_equal [0, 0], r[2]
      thin = RAW.public_send(:"#{prefix}matrixqrunpackq", packed, tau, 1)
      assert_matrix q.map { |row| row.first(1) }, thin
    end
  end

  def test_lq_reconstructs_rectangular_real_and_complex_matrices
    examples.each do |prefix, tall|
      original = adjoint(tall)
      packed = original.map(&:dup)
      tau = RAW.public_send(:"#{prefix}matrixlq", packed)
      assert_equal 2, tau.length
      q = RAW.public_send(:"#{prefix}matrixlqunpackq", packed, tau)
      l = RAW.public_send(:"#{prefix}matrixlqunpackl", packed)
      assert_matrix original, multiply(l, q)
      assert_matrix identity(3), multiply(q, adjoint(q))
      assert_in_delta 0.0, l[0][1].abs, 1e-10
      assert_equal [0, 0], l.map(&:last)
      thin = RAW.public_send(:"#{prefix}matrixlqunpackq", packed, tau, 1)
      assert_matrix q.first(1), thin
    end
  end

  def test_qr_supports_leading_submatrices_and_empty_factors
    matrix = [[3, 5, 88], [0, 2, 99], [8, 7, 66]]
    tau = RAW.rmatrixqr(matrix, 2, 2)
    assert_equal [8, 7, 66], matrix.last
    assert_equal [88, 99], matrix.first(2).map(&:last)
    q = RAW.rmatrixqrunpackq(matrix, tau, nil, 2, 2)
    r = RAW.rmatrixqrunpackr(matrix, 2, 2)
    assert_matrix [[3, 5], [0, 2]], multiply(q, r)
    assert_empty RAW.rmatrixqr([])
    assert_empty RAW.rmatrixqrunpackq([], [])
    assert_raise(ArgumentError) { RAW.rmatrixqrunpackq(matrix, [], 2, 2, 2) }
    assert_raise(ArgumentError) { RAW.rmatrixqrunpackq(matrix, tau, 3, 2, 2) }
  end

  def test_hessenberg_and_real_schur_similarity
    original = [[3, 2, 1], [1, -1, 2], [2, 4, 2]]
    packed = original.map(&:dup)
    tau = RAW.rmatrixhessenberg(packed)
    q = RAW.rmatrixhessenbergunpackq(packed, tau)
    h = RAW.rmatrixhessenbergunpackh(packed)
    assert_in_delta 0.0, h[2][0], 1e-10
    assert_matrix identity(3), multiply(adjoint(q), q)
    assert_matrix original, multiply(multiply(q, h), adjoint(q))

    schur = original.map(&:dup)
    success, vectors = RAW.rmatrixschur(schur)
    assert_true success
    assert_in_delta 0.0, schur[2][0], 1e-10
    assert_matrix identity(3), multiply(adjoint(vectors), vectors)
    assert_matrix original, multiply(multiply(vectors, schur), adjoint(vectors))
  end

  def test_symmetric_and_hermitian_tridiagonal_reductions
    [[:s, 1, 2], [:h, Complex(1, 1), Complex(2, -1)]].each do |prefix, b, c|
      original = [[4, b, c], [b.conj, 3, 2], [c.conj, 2, 6]]
      packed = original.map(&:dup)
      tau, diagonal, off_diagonal = RAW.public_send(:"#{prefix}matrixtd", packed, true)
      q = RAW.public_send(:"#{prefix}matrixtdunpackq", packed, true, tau)
      assert_equal [2, 3, 2], [tau.size, diagonal.size, off_diagonal.size]
      tridiagonal = [[diagonal[0], off_diagonal[0], 0],
                     [off_diagonal[0], diagonal[1], off_diagonal[1]],
                     [0, off_diagonal[1], diagonal[2]]]
      assert_matrix identity(3), multiply(adjoint(q), q)
      assert_matrix original, multiply(multiply(q, tridiagonal), adjoint(q))
      assert_equal original[2][0], packed[2][0]
    end
  end

  private

  def examples
    [
      [:r, [[1, 4], [2, 5], [3, -1]]],
      [:c, [[Complex(1, 2), 4], [2, Complex(5, -2)], [Complex(3, 1), -1]]]
    ]
  end

  def adjoint(matrix)
    matrix.transpose.map { |row| row.map(&:conj) }
  end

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
      row.each_with_index { |value, j| assert_in_delta 0.0, (value - actual[i][j]).abs, 1e-10 }
    end
  end
end
