# frozen_string_literal: true

require_relative '../test_helper'

class AlglibDataAnalysisTest < Test::Unit::TestCase
  def test_pca_returns_orthonormal_vectors_paired_with_their_variances
    data = [[1, 2, 3], [4, 5, 9], [7, 3, 5], [2, 8, 3], [8, 1, 10]]
    reference = RReference.evaluate(<<~R, data: data)
      fit <- prcomp(data, center = TRUE, scale. = FALSE)
      list(variances = fit$sdev^2, covariance = cov(data))
    R
    result = Alglib.pca_build_basis(data)
    variances = result.fetch('s2')
    vectors = result.fetch('v').transpose
    covariance = reference.fetch('covariance')

    assert_equal 3, variances.size
    assert_equal [3, 3, 3], vectors.map(&:size)
    vectors.each_with_index do |vector, index|
      assert_in_delta reference.fetch('variances')[index], variances[index], DELTA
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

  def test_truncated_dense_and_sparse_pca_find_the_leading_component
    raw = Alglib::Raw
    observations = [[-3, 0], [3, 0], [0, -1], [0, 1]]
    widened = observations.map { |row| [*row, 50] } << [50, 50, 50]
    crs = raw.sparsecreatecrsfromdense(observations)
    hash = raw.sparsecopytohash(crs)
    [raw.pcatruncatedsubspace(observations, 1),
     raw.pcatruncatedsubspace(widened, 1, 1e-10, 200, 4, 2),
     raw.pcatruncatedsubspacesparse(crs, 1),
     raw.pcatruncatedsubspacesparse(hash, 1, 1e-10, 200)].each do |result|
      assert_equal [1, 1], result.fetch('v').map(&:size)
      assert_equal 1, result.fetch('s2').size
      assert_in_delta 6.0, result.fetch('s2').first, 1e-8
      coordinates = result.fetch('v').flatten
      assert_in_delta 1.0, coordinates.first.abs, 1e-8
      assert_in_delta 0.0, coordinates.last, 1e-8
    end
    assert_true raw.sparseishash(hash)
  end

  def test_truncated_basis_for_zero_observations_has_the_requested_shape
    raw = Alglib::Raw
    expected = { 's2' => [0.0], 'v' => [[1.0], [0.0], [0.0]] }
    assert_equal expected, raw.pcatruncatedsubspace([], 1, 0.0, 0, 0, 3)
    assert_equal expected, raw.pcatruncatedsubspacesparse(raw.sparsecreatecrsempty(3), 1)
    assert_equal [0.0, 0.0, 0.0], raw.pcabuildbasis([], 0, 3).fetch('s2')
    assert_raise(ArgumentError) { raw.pcatruncatedsubspace([[1, 2]], 3) }
    assert_raise(ArgumentError) { raw.pcatruncatedsubspace([[1, 2]], 1, Float::NAN) }
  end

  def test_ruby_pca_returns_named_components_for_dense_and_sparse_inputs
    observations = [[0, 0], [0, 2], [10, 0], [10, 2]]
    decomposition = Alglib.pca(observations)
    leading = Alglib.pca(Alglib.sparse_matrix(observations), components: 1)
    assert_equal 2, decomposition.variances.size
    assert_equal [1, 1], leading.components.map(&:size)
    assert_in_delta decomposition.variances.first, leading.variances.first, 1e-8
  end

  def test_pca_raises_if_variance_overflows
    assert_raise(FloatDomainError) { Alglib.pca([[Float::MAX], [-Float::MAX]]) }
  end
end
