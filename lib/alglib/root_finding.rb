# frozen_string_literal: true

module Alglib
  # Coefficients are ordered from the constant term to the highest degree.
  def self.polynomial_roots(coefficients)
    coefficients = Arguments.vector!(coefficients, 'coefficients')
    if coefficients.size < 2 || coefficients.last.zero?
      raise ArgumentError, 'a polynomial must have positive degree and a nonzero leading coefficient'
    end

    Raw.polynomialsolve(coefficients)
  end

  # The block returns the residual vector. The Jacobian has one row per
  # residual and one column per unknown.
  #
  # @example Find the positive square root of two
  #   jacobian = ->((x)) { [[2 * x]] }
  #   point, report = Alglib.solve_nonlinear([1], jacobian: jacobian) { |(x)| [x**2 - 2] }
  #   point.first.round(5) # => 1.41421
  def self.solve_nonlinear(initial, jacobian:, equations: nil, tolerance: 1e-8, max_iterations: 0,
                           max_step: nil, progress: nil, &residuals)
    raise ArgumentError, 'a residual block is required' unless residuals
    raise ArgumentError, 'jacobian must be callable' unless jacobian.respond_to?(:call)

    initial = Arguments.vector!(initial, 'initial point')
    equations = initial.size if equations.nil?
    Arguments.integer!(equations, 'equations', min: 1)
    tolerance = Arguments.nonnegative!(tolerance, 'tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    evaluate = ->(point) { Arguments.vector!(residuals.call(point), 'residuals', size: equations) }
    derivatives = ->(point) { [evaluate.call(point), jacobian.call(point)] }

    state = Raw.nleqcreatelm(equations, initial)
    Raw.nleqsetcond(state, tolerance, max_iterations)
    Raw.nleqsetstpmax(state, Arguments.nonnegative!(max_step, 'max_step')) unless max_step.nil?
    Raw.nleqsolve(state, evaluate, derivatives, progress_callback(:nleq, state, progress))
    point, report = Raw.nleqresults(state)
    [report.terminationtype == 1 ? point : nil, report]
  end
end
