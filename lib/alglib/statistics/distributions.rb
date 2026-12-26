# frozen_string_literal: true

module Alglib
  def self.normal_quantile(probability)
    symmetric_quantile(probability) { |tail| Raw.invnormalcdf(tail) }
  end

  def self.student_t_cdf(value, degrees_of_freedom:)
    value = Arguments.number!(value, 'value', infinite: true)
    Arguments.integer!(degrees_of_freedom, 'degrees_of_freedom', min: 1)
    return 0.0 if value == -Float::INFINITY
    return 1.0 if value == Float::INFINITY

    Raw.studenttdistribution(degrees_of_freedom, value)
  end

  def self.student_t_quantile(probability, degrees_of_freedom:)
    Arguments.integer!(degrees_of_freedom, 'degrees_of_freedom', min: 1)
    symmetric_quantile(probability) { |tail| Raw.invstudenttdistribution(degrees_of_freedom, tail) }
  end

  def self.symmetric_quantile(probability)
    rounded = Arguments.in_range!(probability, 0..1, 'probability')
    exact = Arguments.exact_real?(probability) ? probability : rounded
    return -Float::INFINITY if exact.zero?
    return Float::INFINITY if exact == 1

    upper = rounded > 0.5
    # Subtract before rounding an exact input to preserve the upper tail.
    tail = upper ? (1 - exact.to_r).to_f : rounded
    raise FloatDomainError, 'tail probability underflows at working precision' if tail.zero?

    result = yield tail
    upper ? -result : result
  end
  private_class_method :symmetric_quantile
end
