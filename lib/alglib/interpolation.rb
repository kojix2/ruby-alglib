# frozen_string_literal: true

module Alglib
  class ScatteredInterpolant
    def initialize(model, dimensions)
      @model = model
      @dimensions = dimensions
    end

    def call(point)
      Arguments.vector!(point, 'point', size: @dimensions)
      @model.call(point).first
    end
  end

  # A callable interpolant. Cubic splines use natural boundary conditions.
  def self.spline(x, y, method: :cubic)
    Arguments.vector!(x, 'x coordinates')
    raise ArgumentError, 'a spline requires at least two points' if x.size < 2
    raise ArgumentError, 'x coordinates must be distinct' if x.uniq(&:to_f).size != x.size

    Arguments.vector!(y, 'y coordinates', size: x.size)
    case method
    when :linear then Raw.spline1dbuildlinear(x, y)
    when :cubic then Raw.spline1dbuildcubic(x, y, nil, 2, 0.0, 2, 0.0)
    when :monotone then Raw.spline1dbuildmonotone(x, y)
    else raise ArgumentError, 'method must be :linear, :cubic, or :monotone'
    end
  end

  # Return [callable model, report] for scalar inverse-distance weighting.
  def self.interpolate_scattered(points, values, power: 2.0)
    samples = Arguments.samples!(points, values)
    Arguments.positive!(power, 'power')
    builder = Raw.idwbuildercreate(points.first.size)
    Raw.idwbuildersetalgotextbookshepard(builder, power)
    Raw.idwbuildersetpoints(builder, samples)
    model, report = Raw.idwfit(builder)
    [ScatteredInterpolant.new(model, points.first.size), report]
  end

  # The model block receives (parameters, feature_row). An optional gradient
  # callable returns the derivatives of the model with respect to the parameters.
  def self.fit_nonlinear_least_squares(features, targets, initial:, diff_step: nil, gradient: nil,
                                       step_tolerance: 1e-8, max_iterations: 0, &model)
    raise ArgumentError, 'a model block is required' unless model
    raise ArgumentError, 'gradient must be callable' unless gradient.nil? || gradient.respond_to?(:call)
    raise ArgumentError, 'gradient and diff_step are mutually exclusive' if gradient && !diff_step.nil?

    Arguments.matrix!(features, 'features')
    Arguments.vector!(targets, 'targets', size: features.size)
    Arguments.vector!(initial, 'initial parameters')
    Arguments.nonnegative!(step_tolerance, 'step_tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    if gradient
      state = Raw.lsfitcreatefg(features, targets, initial)
      evaluate_gradient = ->(parameters, point) { [model.call(parameters, point), gradient.call(parameters, point)] }
    else
      diff_step = 1e-6 if diff_step.nil?
      Arguments.positive!(diff_step, 'diff_step')
      state = Raw.lsfitcreatef(features, targets, initial, diff_step)
    end
    Raw.lsfitsetcond(state, step_tolerance, max_iterations)
    Raw.lsfitfit(state, model, evaluate_gradient)
    Arguments.solver_result(*Raw.lsfitresults(state))
  end
end
