# frozen_string_literal: true

module Alglib
  def self.sample_moments(...) = Raw.samplemoments(...)
  def self.sample_mean(...) = Raw.samplemean(...)
  def self.sample_variance(...) = Raw.samplevariance(...)
  def self.sample_skewness(...) = Raw.sampleskewness(...)
  def self.sample_kurtosis(...) = Raw.samplekurtosis(...)
  def self.sample_adev(...) = Raw.sampleadev(...)
  def self.sample_median(...) = Raw.samplemedian(...)
  def self.sample_percentile(...) = Raw.samplepercentile(...)
  def self.cov2(...) = Raw.cov2(...)
  def self.pearson_corr2(...) = Raw.pearsoncorr2(...)
  def self.spearman_corr2(...) = Raw.spearmancorr2(...)
  def self.cov_matrix(...) = Raw.covm(...)
  def self.pearson_corr_matrix(...) = Raw.pearsoncorrm(...)
  def self.spearman_corr_matrix(...) = Raw.spearmancorrm(...)
  def self.cov_matrix2(...) = Raw.covm2(...)
  def self.pearson_corr_matrix2(...) = Raw.pearsoncorrm2(...)
  def self.spearman_corr_matrix2(...) = Raw.spearmancorrm2(...)

  def self.rank_data(matrix, ...)
    Raw.rankdata(matrix.map(&:dup), ...)
  end

  def self.rank_data_centered(matrix, ...)
    Raw.rankdatacentered(matrix.map(&:dup), ...)
  end
end
