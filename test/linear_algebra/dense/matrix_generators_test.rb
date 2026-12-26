# frozen_string_literal: true

require_relative '../../test_helper'

class MatrixGeneratorsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_real_and_complex_orthogonal_generators
    [RAW.rmatrixrndorthogonal(4), RAW.cmatrixrndorthogonal(4)].each do |matrix|
      expected = Array.new(4) { |i| Array.new(4) { |j| i == j ? 1 : 0 } }
      assert_matrix expected, multiply(adjoint(matrix), matrix)
    end
    assert_raise(ArgumentError) { RAW.rmatrixrndorthogonal(0) }
  end

  def test_conditioned_generators_preserve_norm_and_requested_condition_number
    condition = 12.0
    general = RAW.rmatrixrndcond(4, condition)
    success, values, = RAW.rmatrixsvd(general, 0, 0)
    assert_true success
    assert_spectrum condition, values

    complex = RAW.cmatrixrndcond(4, condition)
    assert_spectrum condition, eigenvalues(multiply(adjoint(complex), complex), :h).map { |v| Math.sqrt(v) }

    [[:smatrixrndcond, :s], [:hmatrixrndcond, :h],
     [:spdmatrixrndcond, :s], [:hpdmatrixrndcond, :h]].each do |method, prefix|
      matrix = RAW.public_send(method, 4, condition)
      assert_matrix adjoint(matrix), matrix
      values = eigenvalues(matrix, prefix)
      assert_spectrum condition, values.map(&:abs)
      assert values.all?(&:positive?) if method.to_s.match?(/^[sh]pd/)
    end
    assert_raise(ArgumentError) { RAW.rmatrixrndcond(3, 0.5) }
    assert_raise(ArgumentError) { RAW.cmatrixrndcond(3, Float::INFINITY) }
  end

  def test_random_left_and_right_products_preserve_the_corresponding_gram_matrix
    examples = [[:r, [[1, 2], [3, -4], [2, 0]]],
                [:c, [[1, Complex(2, 3)], [3, -4], [Complex(2, -1), 0]]]]
    examples.each do |prefix, original|
      right = original.map(&:dup)
      RAW.public_send(:"#{prefix}matrixrndorthogonalfromtheright", right)
      assert_matrix multiply(original, adjoint(original)), multiply(right, adjoint(right))
      left = original.map(&:dup)
      RAW.public_send(:"#{prefix}matrixrndorthogonalfromtheleft", left)
      assert_matrix multiply(adjoint(original), original), multiply(adjoint(left), left)
    end
  end

  def test_symmetric_and_hermitian_similarity_preserves_the_eigenvalues
    [[:s, 1], [:h, Complex(0, 1)]].each do |prefix, off_diagonal|
      matrix = [[3, off_diagonal], [off_diagonal.conj, 5]]
      eigenvalues_before = eigenvalues(matrix, prefix)
      RAW.public_send(:"#{prefix}matrixrndmultiply", matrix)
      assert_matrix adjoint(matrix), matrix
      assert_equal [0, 0], matrix.each_index.map { |i| matrix[i][i].imaginary }
      eigenvalues_before.zip(eigenvalues(matrix, prefix)).each do |before, after|
        assert_in_delta before, after, 1e-10
      end
    end
  end

  private

  def assert_spectrum(condition, values)
    assert_in_delta 1.0, values.max, 1e-10
    assert_in_delta condition, values.max / values.min, 1e-8
  end

  def eigenvalues(matrix, prefix)
    success, values, = RAW.public_send(:"#{prefix}matrixevd", matrix, true, 0)
    assert_true success
    values
  end

  def adjoint(matrix)
    matrix.transpose.map { |row| row.map(&:conj) }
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
