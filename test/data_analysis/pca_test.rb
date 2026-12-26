# frozen_string_literal: true

require_relative '../test_helper'

class AlglibDataAnalysisTest < Test::Unit::TestCase
  def test_pca_returns_orthonormal_vectors_paired_with_their_variances
    data = [[1, 2, 3], [4, 5, 9], [7, 3, 5], [2, 8, 3], [8, 1, 10]]
    expected = r(<<~R).split.map(&:to_f)
      x <- matrix(c(#{data.flatten.join(',')}), ncol = 3, byrow = TRUE)
      cat(prcomp(x, center = TRUE, scale. = FALSE)$sdev^2, "\n")
    R
    result = Alglib.pca_build_basis(data)
    variances = result.fetch('s2')
    vectors = result.fetch('v').transpose
    covariance = Alglib.cov_matrix(data)

    assert_equal 3, variances.size
    assert_equal [3, 3, 3], vectors.map(&:size)
    vectors.each_with_index do |vector, index|
      assert_in_delta expected[index], variances[index], DELTA
      vectors.each_with_index do |other, other_index|
        dot = vector.zip(other).sum { |left, right| left * right }
        assert_in_delta(index == other_index ? 1.0 : 0.0, dot, DELTA)
      end
      covariance.each_with_index do |row, coordinate|
        transformed = row.zip(vector).sum { |entry, value| entry * value }
        assert_in_delta variances[index] * vector[coordinate], transformed, DELTA
      end
    end
  end

  def test_raw_pca_uses_the_requested_matrix_prefix
    data = [[1, 2, 50], [3, 4, 15], [5, 6, -40], [70, -40, 50]]
    result = Alglib::Raw.pcabuildbasis(data, 3, 2)
    variances = result.fetch('s2')

    assert_equal [2, 2], result.fetch('v').map(&:size)
    assert_equal 2, variances.size
    assert_in_delta 8.0, variances[0], DELTA
    assert_in_delta 0.0, variances[1], DELTA
    assert_raise(ArgumentError) { Alglib::Raw.pcabuildbasis(data, 5, 2) }
    assert_raise(ArgumentError) { Alglib::Raw.pcabuildbasis(data, 3, 4) }
  end
end
