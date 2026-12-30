# frozen_string_literal: true

require_relative '../test_helper'

class AlglibStatisticsTest < Test::Unit::TestCase
  def test_ruby_correlation
    x = [1, 2, 3, 4]
    assert_in_delta(-1, Alglib.correlation(x, x.reverse), DELTA)
    assert_in_delta 1, Alglib.correlation(x, x.map { |i| i**2 }, method: :spearman), DELTA
    assert_raise(ArgumentError) { Alglib.correlation(x, [1]) }
  end

  def test_sample_moments_match_the_corresponding_statistics
    input = [1, 2, 4, 7, 8]
    moments = Alglib.sample_moments(input)
    assert_in_delta Alglib.sample_mean(input), moments.fetch('mean'), DELTA
    assert_in_delta Alglib.sample_variance(input), moments.fetch('variance'), DELTA
    assert_in_delta Alglib.sample_skewness(input), moments.fetch('skewness'), DELTA
    assert_in_delta Alglib.sample_kurtosis(input), moments.fetch('kurtosis'), DELTA
  end

  def test_univariate_statistics_match_r
    rng = Random.new(461)
    samples = [[1, 2], [1, 2, 3], [1.1, 2.2, 3.3, 4.4]]
    samples.concat(Array.new(5) { Array.new(10) { rng.rand(100) / 10.0 } })
    expected = RReference.evaluate(<<~R, samples: samples)
      lapply(samples, function(x) list(
        sample_mean = mean(x),
        sample_variance = var(x),
        sample_skewness = e1071::skewness(x, type = 3),
        sample_kurtosis = e1071::kurtosis(x, type = 3),
        sample_adev = mean(abs(x - mean(x))),
        sample_median = median(x),
        sample_percentile = unname(quantile(x, 0.25, type = 7))
      ))
    R

    assert_equal samples.size, expected.size
    samples.zip(expected).each do |sample, statistics|
      statistics.each do |method, reference|
        actual = method == 'sample_percentile' ? Alglib.sample_percentile(sample, 0.25) : Alglib.public_send(method, sample)
        assert_in_delta reference, actual, DELTA, "#{method} for #{sample.inspect}"
      end
    end
  end

  def test_paired_statistics_match_r
    rng = Random.new(237)
    left = [[1, 2], [1, 2, 3], [1.1, 2.2, 3.3, 4.4]]
    right = [[4, 3], [4, 3, 5], [4.3, 2.6, 5.2, 1.1]]
    left.concat(Array.new(5) { Array.new(10) { rng.rand(100) / 10.0 } })
    right.concat(Array.new(5) { Array.new(10) { rng.rand(100) / 10.0 } })
    expected = RReference.evaluate(<<~R, left: left, right: right)
      Map(function(x, y) list(
        cov2 = cov(x, y),
        pearson_corr2 = cor(x, y),
        spearman_corr2 = cor(x, y, method = "spearman")
      ), left, right)
    R

    assert_equal left.size, expected.size
    left.zip(right, expected).each do |x, y, statistics|
      statistics.each do |method, reference|
        assert_in_delta reference, Alglib.public_send(method, x, y), DELTA, method
      end
    end
  end

  def test_matrix_statistics_match_r
    x = [[1, 3], [4, 1], [5, 6], [9, 3]]
    y = [[7, 2, 9], [5, 4, 7], [1, 1, 0], [4, 9, 6]]
    expected = RReference.evaluate(<<~R, x: x, y: y)
      list(
        cov_matrix = cov(x),
        pearson_corr_matrix = cor(x),
        spearman_corr_matrix = cor(x, method = "spearman"),
        cov_matrix2 = cov(x, y),
        pearson_corr_matrix2 = cor(x, y),
        spearman_corr_matrix2 = cor(x, y, method = "spearman")
      )
    R

    %i[cov_matrix pearson_corr_matrix spearman_corr_matrix].each do |method|
      reference = expected.fetch(method.to_s)
      assert_matrix_matches reference, Alglib.public_send(method, x)
      assert_matrix_matches reference, Alglib.public_send(method, x, 4, 2)
    end
    %i[cov_matrix2 pearson_corr_matrix2 spearman_corr_matrix2].each do |method|
      reference = expected.fetch(method.to_s)
      assert_matrix_matches reference, Alglib.public_send(method, x, y)
      assert_matrix_matches reference, Alglib.public_send(method, x, y, 4, 2, 3)
    end
  end

  def test_cross_statistics_require_matching_rows_only_when_size_is_omitted
    x = [[1.0], [3.0], [6.0]]
    y = [[8.0], [5.0], [2.0]]
    longer_y = y + [[999.0]]

    %i[cov_matrix2 pearson_corr_matrix2 spearman_corr_matrix2].each do |method|
      error = assert_raise(ArgumentError) { Alglib.public_send(method, x, longer_y) }
      assert_match(/row|size|length/i, error.message)
      assert_raise(ArgumentError) { Alglib.public_send(method, longer_y, x) }

      expected = Alglib.public_send(method, x, y).first.first
      actual = Alglib.public_send(method, x, longer_y, 3, 1, 1).first.first
      assert_in_delta expected, actual, DELTA
    end
  end

  def test_row_ranks_match_r_with_ties
    matrix = [[10, 20, 30].freeze, [30, 10, 10].freeze].freeze
    expected = RReference.evaluate(<<~R, matrix: matrix)
      ranks <- t(apply(matrix, 1, rank)) - 1
      list(ranks = ranks, centered = sweep(ranks, 1, rowMeans(ranks)))
    R

    assert_equal expected.fetch('ranks'), Alglib.rank_data(matrix)
    assert_equal expected.fetch('ranks'), Alglib.rank_data(matrix, 2, 3)
    assert_equal expected.fetch('centered'), Alglib.rank_data_centered(matrix)
    assert_equal expected.fetch('centered'), Alglib.rank_data_centered(matrix, 2, 3)
    assert_not_same matrix.last, Alglib.rank_data(matrix, 1, 3).last
    assert_not_same matrix.last, Alglib.rank_data_centered(matrix, 1, 3).last
    assert_equal [[10, 20, 30], [30, 10, 10]], matrix
    assert_raise(ArgumentError) { Alglib.rank_data(nil) }
    assert_raise(ArgumentError) { Alglib.rank_data_centered(nil) }
  end

  private

  def assert_matrix_matches(expected, actual)
    assert_equal expected.map(&:size), actual.map(&:size)
    expected.zip(actual).each do |reference, row|
      reference.zip(row).each { |value, got| assert_in_delta value, got, DELTA }
    end
  end
end
