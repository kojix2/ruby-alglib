# frozen_string_literal: true

module Alglib
  # Coefficients are ordered from the constant term to the highest degree.
  def self.polynomial_roots(coefficients)
    Arguments.vector!(coefficients, 'coefficients')
    if coefficients.size < 2 || coefficients.last.zero?
      raise ArgumentError, 'a polynomial must have positive degree and a nonzero leading coefficient'
    end

    Raw.polynomialsolve(coefficients)
  end

  # The block returns the residual vector. The Jacobian has one row per
  # residual and one column per unknown.
  def self.solve_nonlinear(initial, jacobian:, equations: nil, tolerance: 1e-8, max_iterations: 0, &residuals)
    raise ArgumentError, 'a residual block is required' unless residuals
    raise ArgumentError, 'jacobian must be callable' unless jacobian.respond_to?(:call)

    Arguments.vector!(initial, 'initial point')
    equations = initial.size if equations.nil?
    Arguments.integer!(equations, 'equations', min: 1)
    Arguments.in_range!(tolerance, 0..Float::INFINITY, 'tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    evaluate = ->(point) { Arguments.vector!(residuals.call(point), 'residuals', size: equations) }
    merit = ->(point) { evaluate.call(point).sum { |value| value.to_f**2 } }
    derivatives = ->(point) { [evaluate.call(point), jacobian.call(point)] }

    state = Raw.nleqcreatelm(equations, initial)
    Raw.nleqsetcond(state, tolerance, max_iterations)
    Raw.nleqsolve(state, merit, derivatives)
    point, report = Raw.nleqresults(state)
    [report.terminationtype == 1 ? point : nil, report]
  end
end
