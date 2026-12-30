# frozen_string_literal: true

module Alglib
  TTestPValues = Struct.new(:two_sided, :less, :greater)

  # P-values for a one-sample or independent two-sample t-test. With two
  # samples, mean is the hypothesized difference between their means.
  #
  # @example Test a hypothesized mean
  #   p_values = Alglib.t_test([1, 2, 3, 4], mean: 2.5)
  #   p_values.two_sided # => 1.0
  def self.t_test(sample, other = nil, mean: 0.0, equal_variance: nil)
    sample = Arguments.vector!(sample, 'sample')
    mean = Arguments.number!(mean, 'mean')
    raise ArgumentError, 'a t-test requires at least two observations per sample' if sample.size < 2

    if other.nil?
      raise ArgumentError, 'equal_variance requires a second sample' unless equal_variance.nil?

      p_values = Raw.studentttest1(sample, mean)
    else
      other = Arguments.vector!(other, 'other sample')
      raise ArgumentError, 'a t-test requires at least two observations per sample' if other.size < 2

      Arguments.boolean!(equal_variance, 'equal_variance') unless equal_variance.nil?
      adjusted = mean.zero? ? sample : sample.map { |value| value - mean }
      raise FloatDomainError, 't-test centering produced a nonfinite value' unless adjusted.all?(&:finite?)

      p_values = equal_variance ? Raw.studentttest2(adjusted, other) : Raw.unequalvariancettest(adjusted, other)
    end
    TTestPValues.new(*p_values.values_at('bothtails', 'lefttail', 'righttail'))
  end

  # Test sample normality and return the p-value under the string key "p".
  def self.jarque_bera_test(values, ...)
    { 'p' => Raw.jarqueberatest(values, ...) }
  end
end
