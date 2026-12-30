# frozen_string_literal: true

module Alglib
  SPLINE_SECOND_DERIVATIVE = 2
  private_constant :SPLINE_SECOND_DERIVATIVE

  class ScatteredInterpolant
    def initialize(model, dimensions, scalar: true)
      @scalar = scalar
      @model = model
      @dimensions = dimensions
    end

    def call(point)
      point = Arguments.vector!(point, 'point', size: @dimensions)
      values = @model.call(point)
      raise FloatDomainError, 'interpolation produced a nonfinite value' unless values.all?(&:finite?)

      @scalar ? values.first : values
    end

    # Return nodes indexed by [y][x] or [z][y][x], matching the spline builders.
    def grid(x, y, z = nil)
      axes = [x, y]
      axes << z unless z.nil?
      raise ArgumentError, 'wrong number of axes' unless axes.size == @dimensions

      axes.map! { |axis| Arguments.vector!(axis, 'axis') }
      if @model.is_a?(Raw::RBFModel)
        flat = z.nil? ? Raw.rbfgridcalc2v(@model, *axes) : Raw.rbfgridcalc3v(@model, *axes)
      else
        raise ArgumentError, 'IDW grids require two dimensions' unless z.nil?

        flat = Raw.idwgridcalc2v(@model, *axes)
      end
      width = flat.size / axes.map(&:size).inject(:*)
      nodes = @scalar ? flat : flat.each_slice(width)
      rows = nodes.each_slice(x.size)
      z.nil? ? rows.to_a : rows.each_slice(y.size).to_a
    end
  end

  # A callable interpolant. Cubic splines use natural boundary conditions.
  def self.spline(x, y, method: :cubic, derivatives: nil)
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
    raise ArgumentError, 'derivatives require :hermite' if !derivatives.nil? && method != :hermite

    case method
    when :linear then Raw.spline1dbuildlinear(x, y)
    when :cubic
      Raw.spline1dbuildcubic(x, y, nil, SPLINE_SECOND_DERIVATIVE, 0.0, SPLINE_SECOND_DERIVATIVE, 0.0)
    when :monotone then Raw.spline1dbuildmonotone(x, y)
    when :akima then Raw.spline1dbuildakima(x, y)
    when :modified_akima then Raw.spline1dbuildakimamod(x, y)
    when :catmull_rom then Raw.spline1dbuildcatmullrom(x, y)
    when :hermite then Raw.spline1dbuildhermite(x, y, Arguments.vector!(derivatives, 'derivatives', size: x.size))
    else raise ArgumentError, 'unknown spline method'
    end
  end

  # Scattered values can be scalars or equal-length output vectors.
  def self.interpolate_scattered(points, values, method: :shepard, power: 2.0, radius: nil, layers: nil)
    samples, inputs, outputs, scalar = scattered_samples(points, values)
    builder = Raw.idwbuildercreate(inputs, outputs)
    case method
    when :shepard
      Raw.idwbuildersetalgotextbookshepard(builder, Arguments.positive!(power, 'power'))
    when :modified_shepard
      Raw.idwbuildersetalgotextbookmodshepard(builder, Arguments.positive!(radius, 'radius'))
    when :mstab
      Raw.idwbuildersetalgomstab(builder, Arguments.positive!(radius, 'radius')) unless radius.nil?
      Raw.idwbuildersetnlayers(builder, Arguments.integer!(layers, 'layers', min: 1)) unless layers.nil?
    else raise ArgumentError, 'unknown inverse-distance method'
    end
    Raw.idwbuildersetpoints(builder, samples)
    model, report = Raw.idwfit(builder)
    [model && ScatteredInterpolant.new(model, inputs, scalar: scalar), report]
  end

  class RadialBasisFunction < ScatteredInterpolant
    # Return values and the Jacobian, optionally followed by the Hessians.
    def derivatives(point, second: false)
      point = Arguments.vector!(point, 'point', size: @dimensions)
      Arguments.boolean!(second, 'second')
      second ? Raw.rbfhess(@model, point) : Raw.rbfdiff(@model, point)
    end
  end

  def self.fit_rbf(points, values, method: :thin_plate, penalty: 0.0, radius: nil, layers: 4,
                   scales: nil, trend: :linear)
    samples, inputs, outputs, scalar = scattered_samples(points, values)
    model = Raw.rbfcreate(inputs, outputs)
    penalty = Arguments.nonnegative!(penalty, 'penalty')
    case method
    when :thin_plate then Raw.rbfsetalgothinplatespline(model, penalty)
    when :biharmonic then Raw.rbfsetalgobiharmonic(model, penalty)
    when :multiquadric
      if radius.nil?
        Raw.rbfsetalgomultiquadricauto(model, penalty)
      else
        Raw.rbfsetalgomultiquadricmanual(model, Arguments.positive!(radius, 'radius'), penalty)
      end
    when :hierarchical, :multilayer
      radius = Arguments.positive!(radius, 'radius')
      Arguments.integer!(layers, 'layers', min: 1)
      Raw.public_send("rbfsetalgo#{method}", model, radius, layers, penalty)
    when :qnn then Raw.rbfsetalgoqnn(model)
    else raise ArgumentError, 'unknown radial basis method'
    end
    case trend
    when :linear then Raw.rbfsetlinterm(model)
    when :constant then Raw.rbfsetconstterm(model)
    when :zero then Raw.rbfsetzeroterm(model)
    else raise ArgumentError, 'unknown trend'
    end
    if scales.nil?
      Raw.rbfsetpoints(model, samples)
    else
      Raw.rbfsetpointsandscales(model, samples, Arguments.vector!(scales, 'scales', size: inputs))
    end
    report = Raw.rbfbuildmodel(model)
    solver_result(RadialBasisFunction.new(model, inputs, scalar: scalar), report)
  end

  def self.scattered_samples(points, values)
    points = Arguments.matrix!(points, 'points')
    scalar = !(values.is_a?(Array) && values.first.is_a?(Array))
    values = if scalar
               Arguments.vector!(values, 'values', size: points.size).map { |v| [v] }
             else
               Arguments.matrix!(values, 'values', rows: points.size)
             end
    samples = points.zip(values).map { |point, value| point + value }
    [samples, points.first.size, values.first.size, scalar]
  end
  private_class_method :scattered_samples
end
