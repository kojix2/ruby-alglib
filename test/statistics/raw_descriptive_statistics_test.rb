# frozen_string_literal: true

require_relative '../test_helper'

class RawDescriptiveStatisticsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_sample_statistics_match_the_existing_api_and_use_the_requested_prefix
    values = [1, 2, 4, 7, 8]
    input = values + [:unused]
    n = values.size
    mapping = {
      samplemean: :sample_mean,
      samplevariance: :sample_variance,
      sampleskewness: :sample_skewness,
      samplekurtosis: :sample_kurtosis,
      sampleadev: :sample_adev,
      samplemedian: :sample_median
    }
    mapping.each do |native, ruby|
      assert_in_delta Alglib.public_send(ruby, values), RAW.public_send(native, input, n), DELTA
    end
    assert_equal Alglib.sample_moments(values), RAW.samplemoments(input, n)
    assert_in_delta Alglib.sample_percentile(values, 0.25), RAW.samplepercentile(input, 0.25, n), DELTA
    assert_raise(ArgumentError) { RAW.samplemoments(values, -1) }
  end

  def test_paired_correlations_and_covariance
    x = [1, 2, 3, 4]
    y = [9, 6, 4, 2]
    assert_in_delta Alglib.cov2(x, y), RAW.cov2(x, y, 4), DELTA
    assert_in_delta Alglib.pearson_corr2(x, y), RAW.pearsoncorr2(x, y), DELTA
    assert_in_delta Alglib.spearman_corr2(x, y), RAW.spearmancorr2(x, y), DELTA
    assert_in_delta Alglib.pearson_corr2(x, y), RAW.pearsoncorrelation(x + [:unused], y, 4), DELTA
    assert_in_delta(-1, RAW.spearmanrankcorrelation(x, y), DELTA)
    assert_raise(ArgumentError) { RAW.pearsoncorrelation([1, 2], [1]) }
  end

  def test_matrix_statistics_and_rank_updates
    x = [[1, 2], [2, 5], [4, 3]]
    y = [[2, 5], [3, 7], [7, 6]]
    {
      covm: :cov_matrix,
      pearsoncorrm: :pearson_corr_matrix,
      spearmancorrm: :spearman_corr_matrix
    }.each do |native, ruby|
      assert_equal Alglib.public_send(ruby, x), RAW.public_send(native, x)
    end
    {
      covm2: :cov_matrix2,
      pearsoncorrm2: :pearson_corr_matrix2,
      spearmancorrm2: :spearman_corr_matrix2
    }.each do |native, ruby|
      assert_equal Alglib.public_send(ruby, x, y), RAW.public_send(native, x, y + [[999, 999]], 3)
    end
    assert_raise(ArgumentError) { RAW.covm2(x, y + [[0, 0]]) }

    ranked = [[30, 10, 20, 999], [4, 2, 1, 998]]
    assert_same ranked, RAW.rankdata(ranked, 1, 3)
    assert_equal [[2, 0, 1, 999], [4, 2, 1, 998]], ranked
    assert_same ranked, RAW.rankdatacentered(ranked, 1, 3)
    assert_equal [[1, -1, 0, 999], [4, 2, 1, 998]], ranked
    assert_raise(FrozenError) { RAW.rankdata([[1, 2]].freeze) }
  end
end
