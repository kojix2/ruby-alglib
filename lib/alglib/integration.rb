# frozen_string_literal: true

module Alglib
  # Return [integral, report] for a function on a finite interval.
  #
  # @example Integrate over half a period
  #   area, report = Alglib.integrate(0, Math::PI) { |x| Math.sin(x) }
  #   area.round(6) # => 2.0
  def self.integrate(left, right, max_width: nil, singularities: nil, distances: false, &integrand)
    raise ArgumentError, 'an integrand block is required' unless integrand

    left = Arguments.number!(left, 'left endpoint')
    right = Arguments.number!(right, 'right endpoint')
    Arguments.boolean!(distances, 'distances')
    if !singularities.nil?
      raise ArgumentError, 'singularities and max_width are mutually exclusive' unless max_width.nil?

      exponents = Arguments.vector!(singularities, 'singularities', size: 2)
      raise ArgumentError, 'endpoint exponents must exceed -1' unless exponents.all? { |e| e > -1 }

      state = Raw.autogksingular(left, right, *exponents)
    elsif !max_width.nil?
      state = Raw.autogksmoothw(left, right, Arguments.positive!(max_width, 'max_width'))
    else
      state = Raw.autogksmooth(left, right)
    end
    evaluate = distances ? integrand : ->(x, _left_distance, _right_distance) { integrand.call(x) }
    Raw.autogkintegrate(state, evaluate)
    solver_result(*Raw.autogkresults(state))
  end

  QuadratureRule = Struct.new(:nodes, :weights, :gauss_weights, :status) do
    # Evaluate the block at each node and return the weighted sum.
    def integrate
      raise ArgumentError, 'an integrand block is required' unless block_given?

      nodes.zip(weights).sum { |x, weight| weight * Arguments.number!(yield(x), 'integrand') }
    end
  end

  # Order is the total number of nodes, including the additional Kronrod nodes.
  def self.gauss_quadrature(order, family: :legendre, alpha: 0.0, beta: 0.0, kronrod: false)
    Arguments.boolean!(kronrod, 'kronrod')
    Arguments.integer!(order, 'order', min: kronrod ? 3 : 1)
    raise ArgumentError, 'Kronrod order must be odd' if kronrod && order.even?

    alpha = Arguments.number!(alpha, 'alpha')
    beta = Arguments.number!(beta, 'beta')
    raise ArgumentError, 'weight exponents must exceed -1' if alpha <= -1 || beta <= -1

    result = case family
             when :legendre
               kronrod ? Raw.gkqgenerategausslegendre(order) : Raw.gqgenerategausslegendre(order)
             when :jacobi
               kronrod ? Raw.gkqgenerategaussjacobi(order, alpha, beta) : Raw.gqgenerategaussjacobi(order, alpha, beta)
             when :laguerre then Raw.gqgenerategausslaguerre(order, alpha) unless kronrod
             when :hermite then Raw.gqgenerategausshermite(order) unless kronrod
             end
    raise ArgumentError, 'unsupported quadrature rule' unless result

    quadrature_rule(*result)
  end

  # Build a quadrature rule from three-term recurrence coefficients and the total mass of the measure.
  def self.quadrature_from_recurrence(order, alpha:, beta:, mass:, method: :gauss, endpoints: [])
    Arguments.integer!(order, 'order', min: 1)
    alpha = Arguments.vector!(alpha, 'alpha')
    beta = Arguments.vector!(beta, 'beta')
    mass = Arguments.positive!(mass, 'mass')
    length = { gauss: 0, kronrod: 0, radau: 1, lobatto: 2 }.fetch(method) { raise ArgumentError, 'unknown rule' }
    endpoints = Arguments.vector!(endpoints, 'endpoints', size: length, empty: true)
    result = case method
             when :gauss then Raw.gqgeneraterec(alpha, beta, mass, order)
             when :kronrod then Raw.gkqgeneraterec(alpha, beta, mass, order)
             when :radau then Raw.gqgenerategaussradaurec(alpha, beta, mass, *endpoints, order)
             when :lobatto then Raw.gqgenerategausslobattorec(alpha, beta, mass, *endpoints, order)
             end
    quadrature_rule(*result)
  end

  def self.quadrature_rule(status, nodes, weights, gauss_weights = nil)
    raise ArgumentError, 'invalid quadrature parameters' if status == -1
    raise FloatDomainError, "quadrature failed with status #{status}" unless status.positive?

    QuadratureRule.new(nodes, weights, gauss_weights, status)
  end
  private_class_method :quadrature_rule
end
