# frozen_string_literal: true

module Alglib
  # Build a callable polynomial through all samples. For a regular grid, pass the two endpoints as x.
  def self.interpolate_polynomial(x, y, grid: nil)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y', size: grid.nil? ? x.size : nil)
    return Raw.polynomialbuild(x, y) if grid.nil?

    raise ArgumentError, 'expected [left, right]' unless x.size == 2 && x.first < x.last

    case grid
    when :uniform then Raw.polynomialbuildeqdist(*x, y)
    when :chebyshev_first then Raw.polynomialbuildcheb1(*x, y)
    when :chebyshev_second then Raw.polynomialbuildcheb2(*x, y)
    else raise ArgumentError, 'unknown polynomial grid'
    end
  end

  # Build a Floater–Hormann interpolant of the given order or supply one barycentric weight per knot.
  def self.interpolate_rational(x, y, order: nil, weights: nil)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y', size: x.size)
    unless weights.nil?
      raise ArgumentError, 'weights and order are mutually exclusive' unless order.nil?

      return Raw.barycentricbuildxyw(x, y, Arguments.vector!(weights, 'weights', size: x.size))
    end
    order = [3, x.size - 1].min if order.nil?
    Arguments.integer!(order, 'order', min: 0)
    raise ArgumentError, 'order must be less than the sample count' if order >= x.size

    Raw.barycentricbuildfloaterhormann(x, y, order)
  end

  # Ascending powers, or Chebyshev coefficients on a given interval.
  def self.polynomial(coefficients, interval: nil)
    coefficients = Arguments.vector!(coefficients, 'coefficients')
    return Raw.polynomialpow2bar(coefficients) if interval.nil?

    Raw.polynomialcheb2bar(coefficients, *Arguments.vector!(interval, 'interval', size: 2))
  end

  # Return coefficients in ascending power order, or Chebyshev coefficients on the given interval.
  def self.polynomial_coefficients(model, interval: nil)
    return Raw.polynomialbar2pow(model) if interval.nil?

    Raw.polynomialbar2cheb(model, *Arguments.vector!(interval, 'interval', size: 2))
  end

  # Return the value and first two derivatives of a polynomial or rational interpolant at x.
  def self.barycentric_derivatives(model, x)
    Raw.barycentricdiff2(model, Arguments.number!(x, 'x'))
  end

  # Fit a polynomial by least squares and return the callable model and fit report.
  def self.fit_polynomial(x, y, degree:, weights: nil, constraints: [])
    Arguments.integer!(degree, 'degree', min: 0)
    fit_basis(:polynomialfit, x, y, degree + 1, weights, constraints)
  end

  # Fit a rational curve with the requested number of basis nodes. Return the interpolant and report.
  def self.fit_rational(x, y, basis:, weights: nil, constraints: [])
    fit_basis(:barycentricfitfloaterhormann, x, y, basis, weights, constraints)
  end

  # Fit a smoothing spline or choose a cubic, Hermite or penalized fit. Return the spline and fit report.
  def self.fit_spline(x, y, basis:, method: :smooth, penalty: 0.0, weights: nil, constraints: [])
    if method == :penalized
      raise ArgumentError, 'penalized fits do not take constraints' unless constraints == []

      x = Arguments.vector!(x, 'x')
      y = Arguments.vector!(y, 'y', size: x.size)
      Arguments.integer!(basis, 'basis', min: 4)
      rho = Arguments.number!(penalty, 'log10 penalty')
      if weights.nil?
        status, model, report = Raw.spline1dfitpenalized(x, y, basis, rho)
      else
        w = Arguments.vector!(weights, 'weights', size: x.size)
        status, model, report = Raw.spline1dfitpenalizedw(x, y, w, basis, rho)
      end
      return [status.positive? ? model : nil, report]
    end
    if method == :smooth
      raise ArgumentError, 'smooth fits do not take weights or constraints' unless weights.nil? && constraints == []

      x = Arguments.vector!(x, 'x')
      y = Arguments.vector!(y, 'y', size: x.size)
      Arguments.integer!(basis, 'basis', min: 4)
      return Raw.spline1dfit(x, y, basis, Arguments.nonnegative!(penalty, 'penalty'))
    end
    raise ArgumentError, 'penalty requires a smooth fit' unless penalty == 0
    raise ArgumentError, 'unknown fitting method' unless %i[cubic hermite].include?(method)

    fit_basis("spline1dfit#{method}", x, y, basis, weights, constraints)
  end

  # Each constraint is [x, required value, derivative order].
  def self.fit_basis(operation, x, y, basis, weights, constraints)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y', size: x.size)
    Arguments.integer!(basis, 'basis', min: 1)
    raise ArgumentError, 'constraints must be an array' unless constraints.is_a?(Array)
    return Raw.public_send(operation, x, y, basis) if weights.nil? && constraints.empty?

    weights = weights.nil? ? Array.new(x.size, 1.0) : Arguments.vector!(weights, 'weights', size: x.size)
    xc, yc, orders = [], [], []
    constraints.each do |row|
      unless row.is_a?(Array) && row.size == 3 && [0, 1].include?(row.last) && row.last.is_a?(Integer)
        raise ArgumentError, 'expected [x, value, order] with order 0 or 1'
      end
      xc << Arguments.number!(row[0], 'constraint location')
      yc << Arguments.number!(row[1], 'constraint value')
      orders << row[2]
    end
    Raw.public_send("#{operation}wc", x, y, weights, xc, yc, orders, basis)
  end
  private_class_method :fit_basis

  # Each equality constraint contains one multiplier per coefficient, then the target.
  def self.fit_linear_least_squares(features, targets, weights: nil, constraints: nil)
    x = Arguments.matrix!(features, 'features')
    y = Arguments.vector!(targets, 'targets', size: x.size)
    w = Arguments.vector!(weights, 'weights', size: x.size) unless weights.nil?
    c = Arguments.matrix!(constraints, 'constraints', columns: x.first.size + 1) unless constraints.nil?
    return Raw.lsfitlinearwc(y, w, x, c) if w && c
    return Raw.lsfitlinearw(y, w, x) if w
    return Raw.lsfitlinearc(y, x, c) if c

    Raw.lsfitlinear(y, x)
  end

  LogisticCurve = Struct.new(:coefficients) do
    # Evaluate the fitted four- or five-parameter curve at a nonnegative input.
    def call(x)
      x = Arguments.nonnegative!(x, 'x')
      coefficients.size == 4 ? Raw.logisticcalc4(x, *coefficients) : Raw.logisticcalc5(x, *coefficients)
    end
  end

  # Fit a four- or five-parameter logistic curve with optional fixed asymptotes. Return the model and
  # report.
  def self.fit_logistic_curve(x, y, parameters: 4, left: nil, right: nil,
                              penalty: 0.0, step_tolerance: 0.0, restarts: 0)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y', size: x.size)
    raise ArgumentError, 'parameters must be 4 or 5' unless [4, 5].include?(parameters) && parameters.is_a?(Integer)

    left = Arguments.number!(left, 'left') unless left.nil?
    right = Arguments.number!(right, 'right') unless right.nil?
    penalty = Arguments.nonnegative!(penalty, 'penalty')
    tolerance = Arguments.nonnegative!(step_tolerance, 'step_tolerance')
    Arguments.integer!(restarts, 'restarts', min: 0)
    if penalty.positive? || tolerance.positive? || restarts.positive?
      coefficients, report = Raw.logisticfit45x(x, y, left, right, parameters == 4, penalty, tolerance, restarts)
      coefficients = coefficients.take(parameters) if coefficients
    elsif left.nil? && right.nil?
      coefficients, report = Raw.public_send("logisticfit#{parameters}", x, y)
    else
      coefficients, report = Raw.public_send("logisticfit#{parameters}ec", x, y, left, right)
    end
    [coefficients && LogisticCurve.new(coefficients.freeze), report]
  end

  # Fit a sphere to point rows. Return center and radius, or center and both radii for a minimum zone.
  def self.fit_sphere(points, method: :least_squares, tolerance: 0.0, max_iterations: 0)
    points = Arguments.matrix!(points, 'points')
    tolerance = Arguments.nonnegative!(tolerance, 'tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    if tolerance.positive? || max_iterations.positive?
      type = %i[least_squares circumscribed inscribed minimum_zone].index(method)
      raise ArgumentError, 'unknown sphere fit' unless type

      center, inner, outer = Raw.fitspherex(points, type, tolerance, max_iterations)
      return [center, inner, outer] if type == 3

      return [center, type == 1 ? outer : inner]
    end
    case method
    when :least_squares then Raw.fitspherels(points)
    when :circumscribed then Raw.fitspheremc(points)
    when :inscribed then Raw.fitspheremi(points)
    when :minimum_zone then Raw.fitspheremz(points)
    else raise ArgumentError, 'unknown sphere fit'
    end
  end
end
