# frozen_string_literal: true

module Alglib
  SPLINE_SECOND_DERIVATIVE = 2
  private_constant :SPLINE_SECOND_DERIVATIVE

  class ScatteredInterpolant
    def initialize(model, dimensions)
      @model = model
      @dimensions = dimensions
    end

    def call(point)
      point = Arguments.vector!(point, 'point', size: @dimensions)
      value = @model.call(point).first
      raise FloatDomainError, 'interpolation produced a nonfinite value' unless value.finite?

      value
    end
  end

  # A callable interpolant. Cubic splines use natural boundary conditions.
  def self.spline(x, y, method: :cubic)
    x = Arguments.vector!(x, 'x coordinates')
    raise ArgumentError, 'a spline requires at least two points' if x.size < 2

    # ALGLIB checks whether the sorted knots stay distinct after normalization to [1, 2].
    sorted = x.sort
    origin = sorted.first
    span = sorted.last - origin
    unless span.finite? && span.positive? &&
           sorted.map { |point| 1.0 + (point - origin) / span }.each_cons(2).all? { |left, right| left < right }
      raise ArgumentError, 'x coordinates must be distinct at working precision'
    end

    y = Arguments.vector!(y, 'y coordinates', size: x.size)
    case method
    when :linear then Raw.spline1dbuildlinear(x, y)
    when :cubic
      Raw.spline1dbuildcubic(x, y, nil, SPLINE_SECOND_DERIVATIVE, 0.0, SPLINE_SECOND_DERIVATIVE, 0.0)
    when :monotone then Raw.spline1dbuildmonotone(x, y)
    else raise ArgumentError, 'method must be :linear, :cubic, or :monotone'
    end
  end

  # Return [callable model, report] for scalar inverse-distance weighting.
  def self.interpolate_scattered(points, values, power: 2.0)
    points = Arguments.matrix!(points, 'points')
    values = Arguments.vector!(values, 'values', size: points.size)
    power = Arguments.positive!(power, 'power')
    samples = points.zip(values).map { |point, value| [*point, value] }
    builder = Raw.idwbuildercreate(points.first.size)
    Raw.idwbuildersetalgotextbookshepard(builder, power)
    Raw.idwbuildersetpoints(builder, samples)
    model, report = Raw.idwfit(builder)
    [model && ScatteredInterpolant.new(model, points.first.size), report]
  end
end
