# frozen_string_literal: true

module Alglib
  def self.pearson_correlation_significance(...) = Raw.pearsoncorrelationsignificance(...)
  def self.spearman_rank_correlation_significance(...) = Raw.spearmanrankcorrelationsignificance(...)
  def self.f_test(...) = Raw.ftest(...)
  def self.one_sample_variance_test(...) = Raw.onesamplevariancetest(...)
  def self.wilcoxon_signed_rank_test(...) = Raw.wilcoxonsignedranktest(...)
  def self.mann_whitney_u_test(...) = Raw.mannwhitneyutest(...)
  def self.student_test_1(...) = Raw.studentttest1(...)
  def self.student_test_2(...) = Raw.studentttest2(...)
  def self.unequal_variance_t_test(...) = Raw.unequalvariancettest(...)

  # P-values for a one-sample or independent two-sample t-test. With two
  # samples, mean is the hypothesized difference between their means.
  def self.t_test(sample, other = nil, mean: 0.0, equal_variance: false)
    Arguments.vector!(sample, 'sample')
    Arguments.number!(mean, 'mean')
    Arguments.boolean!(equal_variance, 'equal_variance')
    raise ArgumentError, 'a t-test requires at least two observations per sample' if sample.size < 2

    return Raw.studentttest1(sample, mean) if other.nil?

    Arguments.vector!(other, 'other sample')
    raise ArgumentError, 'a t-test requires at least two observations per sample' if other.size < 2

    adjusted = mean.zero? ? sample : sample.map { |value| value - mean }
    equal_variance ? Raw.studentttest2(adjusted, other) : Raw.unequalvariancettest(adjusted, other)
  end

  def self.jarque_bera_test(values, ...)
    { 'p' => Raw.jarqueberatest(values, ...) }
  end
end
