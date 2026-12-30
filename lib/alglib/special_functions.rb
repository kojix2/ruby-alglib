# frozen_string_literal: true

module Alglib
  # Evaluate a classical orthogonal polynomial of the given degree.
  #
  # @example Evaluate the second Legendre polynomial
  #   Alglib.orthogonal_polynomial(:legendre, 2, 0) # => -0.5
  def self.orthogonal_polynomial(family, degree, x)
    Arguments.integer!(degree, 'degree', min: 0)
    x = Arguments.number!(x, 'x')
    case family
    when :chebyshev then Raw.chebyshevcalculate(1, degree, x)
    when :chebyshev_second then Raw.chebyshevcalculate(2, degree, x)
    when :hermite then Raw.hermitecalculate(degree, x)
    when :laguerre then Raw.laguerrecalculate(degree, x)
    when :legendre then Raw.legendrecalculate(degree, x)
    else raise ArgumentError, 'unknown polynomial family'
    end
  end

  # Evaluate a sum with coefficients in ascending degree order.
  def self.orthogonal_series(family, coefficients, x)
    coefficients = Arguments.vector!(coefficients, 'coefficients')
    degree = coefficients.size - 1
    x = Arguments.number!(x, 'x')
    case family
    when :chebyshev then Raw.chebyshevsum(coefficients, 1, degree, x)
    when :chebyshev_second then Raw.chebyshevsum(coefficients, 2, degree, x)
    when :hermite then Raw.hermitesum(coefficients, degree, x)
    when :laguerre then Raw.laguerresum(coefficients, degree, x)
    when :legendre then Raw.legendresum(coefficients, degree, x)
    else raise ArgumentError, 'unknown polynomial family'
    end
  end

  # Return the coefficients of the degree-n polynomial in ascending powers of x.
  def self.orthogonal_coefficients(family, degree)
    Arguments.integer!(degree, 'degree', min: 0)
    case family
    when :chebyshev then Raw.chebyshevcoefficients(degree)
    when :hermite then Raw.hermitecoefficients(degree)
    when :laguerre then Raw.laguerrecoefficients(degree)
    when :legendre then Raw.legendrecoefficients(degree)
    else raise ArgumentError, 'unknown polynomial family'
    end
  end

  # Convert first-kind Chebyshev series coefficients to ascending powers of x.
  def self.chebyshev_to_power(coefficients)
    coefficients = Arguments.vector!(coefficients, 'coefficients')
    Raw.fromchebyshev(coefficients, coefficients.size - 1)
  end
end
