# frozen_string_literal: true

module Alglib
  def self.normal_quantile(probability)
    probability = Arguments.in_range!(probability, 0..1, 'probability')
    return -Float::INFINITY if probability.zero?
    return Float::INFINITY if probability == 1

    Raw.invnormalcdf(probability)
  end

  def self.student_t_cdf(value, degrees_of_freedom:)
    value = Arguments.number!(value, 'value', infinite: true)
    Arguments.integer!(degrees_of_freedom, 'degrees_of_freedom', min: 1)
    return 0.0 if value == -Float::INFINITY
    return 1.0 if value == Float::INFINITY

    Raw.studenttdistribution(degrees_of_freedom, value)
  end

  def self.student_t_quantile(probability, degrees_of_freedom:)
    probability = Arguments.in_range!(probability, 0..1, 'probability')
    Arguments.integer!(degrees_of_freedom, 'degrees_of_freedom', min: 1)
    return -Float::INFINITY if probability.zero?
    return Float::INFINITY if probability == 1

    Raw.invstudenttdistribution(degrees_of_freedom, probability)
  end
end
