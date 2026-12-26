# frozen_string_literal: true

module Alglib
  TTestPValues = Struct.new(:two_sided, :less, :greater)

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
  def self.t_test(sample, other = nil, mean: 0.0, equal_variance: nil)
    Arguments.vector!(sample, 'sample')
    Arguments.number!(mean, 'mean')
    raise ArgumentError, 'a t-test requires at least two observations per sample' if sample.size < 2

    if other.nil?
      raise ArgumentError, 'equal_variance requires a second sample' unless equal_variance.nil?

      p_values = Raw.studentttest1(sample, mean)
    else
      Arguments.vector!(other, 'other sample')
      raise ArgumentError, 'a t-test requires at least two observations per sample' if other.size < 2

      Arguments.boolean!(equal_variance, 'equal_variance') unless equal_variance.nil?
      adjusted = mean.zero? ? sample : sample.map { |value| value - mean }
      p_values = equal_variance ? Raw.studentttest2(adjusted, other) : Raw.unequalvariancettest(adjusted, other)
    end
    TTestPValues.new(*p_values.values_at('bothtails', 'lefttail', 'righttail'))
  end

  def self.jarque_bera_test(values, ...)
    { 'p' => Raw.jarqueberatest(values, ...) }
  end
end
