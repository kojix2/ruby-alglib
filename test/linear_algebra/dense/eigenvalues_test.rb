# frozen_string_literal: true

require_relative '../../test_helper'

class EigenvaluesTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_symmetric_and_hermitian_eigenvalues_can_be_selected_by_range_or_index
    [[:s, 1], [:h, Complex(0, 1)]].each do |prefix, off_diagonal|
      input = [[4, off_diagonal, 0], [99, 4, 0], [99, 99, 7]]
      full = [[4, off_diagonal, 0], [off_diagonal.conj, 4, 0], [0, 0, 7]]
      assert_eigenpairs [3, 5, 7], full, *RAW.public_send(:"#{prefix}matrixevd", input, true)
      assert_eigenpairs [5, 7], full, *RAW.public_send(:"#{prefix}matrixevdr", input, true, 3.5, 7.5)
      assert_eigenpairs [3, 5], full, *RAW.public_send(:"#{prefix}matrixevdi", input, true, 0, 1)
      no_vectors = RAW.public_send(:"#{prefix}matrixevd", input, true, 0)
      assert_true no_vectors[0]
      assert_vector [3, 5, 7], no_vectors[1]
      assert_empty no_vectors[2]
      assert_equal [true, [], []], RAW.public_send(:"#{prefix}matrixevdr", input, true, 8.0, 9.0)
      assert_raise(ArgumentError) { RAW.public_send(:"#{prefix}matrixevdi", input, true, 0, 3) }
    end
  end

  def test_real_nonsymmetric_evd_keeps_the_conjugate_eigenvector_columns
    matrix = [[0, -1], [1, 0]]
    success, real, imaginary, left, right = RAW.rmatrixevd(matrix)
    assert_true success
    assert_vector [0, 0], real
    assert_vector [-1, 1], imaginary.sort
    assert_equal [2, 2], left.map(&:size)
    assert_equal [2, 2], right.map(&:size)

    positive = imaginary.index { |value| value.positive? }
    lambda = Complex(real[positive], imaginary[positive])
    vector = right.map { |row| Complex(row[positive], row[positive + 1]) }
    assert_vector vector.map { |value| lambda * value }, multiply_vector(matrix, vector)
  end

  def test_tridiagonal_evd_returns_the_requested_part_of_the_spectrum
    diagonal = [4, 4, 7]
    off_diagonal = [1, 0]
    full = [[4, 1, 0], [1, 4, 0], [0, 0, 7]]
    assert_eigenpairs [3, 5, 7], full, *RAW.smatrixtdevd(diagonal, off_diagonal)
    assert_eigenpairs [3, 5], full, *RAW.smatrixtdevdi(diagonal, off_diagonal, 0, 1)
    assert_eigenpairs [5, 7], full, *RAW.smatrixtdevdr(diagonal, off_diagonal, 3.5, 7.5)
    assert_equal [4, 4, 7], diagonal

    swap = [[0, 0, 1], [0, 1, 0], [1, 0, 0]]
    transformed = [[7, 0, 0], [0, 4, 1], [0, 1, 4]]
    assert_eigenpairs [3, 5, 7], transformed, *RAW.smatrixtdevd(diagonal, off_diagonal, 1, swap)
    ok, values, first_row = RAW.smatrixtdevd(diagonal, off_diagonal, 3)
    assert_true ok
    assert_vector [3, 5, 7], values
    assert_equal [3], first_row.map(&:size)
    assert_raise(ArgumentError) { RAW.smatrixtdevd(diagonal, off_diagonal, 1) }
  end

  def test_generalized_eigenproblem_can_be_reduced_to_a_symmetric_system
    left = [[2, 1], [1, 10]]
    metric = [[1, 0], [0, 2]]
    success, values, vectors = RAW.smatrixgevd(left, true, metric, true)
    assert_true success
    assert_equal 2, values.size
    vectors.transpose.each_with_index do |vector, i|
      expected = multiply_vector(metric, vector).map { |value| values[i] * value }
      assert_vector expected, multiply_vector(left, vector)
    end

    reduced = left.map(&:dup)
    success, transform, upper = RAW.smatrixgevdreduce(reduced, true, metric, true)
    assert_true success
    assert_include [true, false], upper
    reduced_ok, reduced_values, reduced_vectors = RAW.smatrixevd(reduced, true)
    assert_true reduced_ok
    assert_vector values, reduced_values
    reduced_vectors.transpose.each_with_index do |vector, i|
      mapped = multiply_vector(transform, vector)
      assert_vector multiply_vector(metric, mapped).map { |value| values[i] * value },
                    multiply_vector(left, mapped)
    end

    assert_equal [false, nil, nil], RAW.smatrixgevd(left, true, [[-1, 0], [0, 1]], true)
    assert_raise(ArgumentError) { RAW.smatrixgevdreduce(reduced, true, metric, true, 4) }
  end

  private

  def multiply_vector(matrix, vector)
    matrix.map { |row| row.zip(vector).sum { |a, b| a * b } }
  end

  def assert_vector(expected, actual)
    assert_equal expected.length, actual.length
    expected.zip(actual).each { |a, b| assert_in_delta 0.0, (a - b).abs, 1e-9 }
  end

  def assert_eigenpairs(expected, matrix, success, values, vectors)
    assert_true success
    assert_vector expected, values
    assert_equal values.length, vectors.transpose.length
    vectors.transpose.each_with_index do |vector, i|
      assert_in_delta 1.0, vector.sum { |value| value.abs**2 }, 1e-9
      assert_vector vector.map { |value| values[i] * value }, multiply_vector(matrix, vector)
    end
  end
end
