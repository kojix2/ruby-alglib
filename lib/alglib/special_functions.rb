# frozen_string_literal: true

module Alglib
  def self.gamma_function(...) = Raw.gammafunction(...)
  def self.lngamma(...) = Raw.lngamma(...)
  def self.error_function(...) = Raw.errorfunction(...)
  def self.error_functionc(...) = Raw.errorfunctionc(...)
  def self.normal_pdf(...) = Raw.normalpdf(...)
  def self.normal_cdf(...) = Raw.normalcdf(...)
  def self.inv_erf(...) = Raw.inverf(...)
  def self.inv_normal_cdf(...) = Raw.invnormalcdf(...)
  def self.bivariate_normal_pdf(...) = Raw.bivariatenormalpdf(...)
  def self.bivariate_normal_cdf(...) = Raw.bivariatenormalcdf(...)
  def self.incomplete_beta(...) = Raw.incompletebeta(...)
  def self.inv_incomplete_beta(...) = Raw.invincompletebeta(...)
  def self.student_t_distribution(...) = Raw.studenttdistribution(...)
  def self.inv_student_t_distribution(...) = Raw.invstudenttdistribution(...)
  def self.f_distribution(...) = Raw.fdistribution(...)
  def self.fc_distribution(...) = Raw.fcdistribution(...)
  def self.inv_f_distribution(...) = Raw.invfdistribution(...)
  def self.incomplete_gamma(...) = Raw.incompletegamma(...)
  def self.incomplete_gamma_c(...) = Raw.incompletegammac(...)
  def self.inv_incomplete_gamma_c(...) = Raw.invincompletegammac(...)
  def self.chi_square_distribution(...) = Raw.chisquaredistribution(...)
  def self.chi_square_c_distribution(...) = Raw.chisquarecdistribution(...)
  def self.inv_chi_square_distribution(...) = Raw.invchisquaredistribution(...)
  def self.binomial_distribution(...) = Raw.binomialdistribution(...)
  def self.binomial_c_distribution(...) = Raw.binomialcdistribution(...)
  def self.inv_binomial_distribution(...) = Raw.invbinomialdistribution(...)
  def self.exponential_integralei(...) = Raw.exponentialintegralei(...)
  def self.exponential_integralen(...) = Raw.exponentialintegralen(...)
  def self.poisson_distribution(...) = Raw.poissondistribution(...)
  def self.poisson_c_distribution(...) = Raw.poissoncdistribution(...)
  def self.inv_poisson_distribution(...) = Raw.invpoissondistribution(...)
  def self.beta(...) = Raw.beta(...)

  def self.normal_quantile(probability)
    Arguments.in_range!(probability, 0..1, 'probability')
    return -Float::INFINITY if probability.zero?
    return Float::INFINITY if probability == 1

    Raw.invnormalcdf(probability)
  end

  def self.student_t_cdf(value, degrees_of_freedom:)
    Arguments.number!(value, 'value', infinite: true)
    Arguments.integer!(degrees_of_freedom, 'degrees_of_freedom', min: 1)
    return 0.0 if value == -Float::INFINITY
    return 1.0 if value == Float::INFINITY

    Raw.studenttdistribution(degrees_of_freedom, value)
  end

  def self.student_t_quantile(probability, degrees_of_freedom:)
    Arguments.in_range!(probability, 0..1, 'probability')
    Arguments.integer!(degrees_of_freedom, 'degrees_of_freedom', min: 1)
    return -Float::INFINITY if probability.zero?
    return Float::INFINITY if probability == 1

    Raw.invstudenttdistribution(degrees_of_freedom, probability)
  end
end
