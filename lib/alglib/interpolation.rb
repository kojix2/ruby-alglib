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

    # Evaluate at one coordinate vector and return a scalar or vector matching the training outputs.
    def call(point)
      point = Arguments.vector!(point, 'point', size: @dimensions)
      values = @model.call(point)
      raise FloatDomainError, 'interpolation produced a nonfinite value' unless values.all?(&:finite?)

      @scalar ? values.first : values
    end

    # Store model data, input dimension and output shape for Alglib.load_interpolant.
    def to_h
      if @model.is_a?(Raw::RBFModel)
        { type: :rbf, data: Raw.rbfserialize(@model), scalar: @scalar, dimensions: @dimensions }
      else
        { type: :idw, data: Raw.idwserialize(@model), scalar: @scalar, dimensions: @dimensions }
      end
    end

    # Return nodes indexed by [y][x] or [z][y][x], matching the spline builders.
    def grid(x, y, z = nil, mask: nil)
      axes = [x, y]
      axes << z unless z.nil?
      raise ArgumentError, 'wrong number of axes' unless axes.size == @dimensions

      axes.map! { |axis| Arguments.vector!(axis, 'axis') }
      total = axes.map(&:size).inject(:*)
      unless mask.nil?
        unless mask.is_a?(Array) && mask.size == total
          raise ArgumentError, 'expected one boolean per grid node, x varying fastest'
        end
        mask.each { |flag| Arguments.boolean!(flag, 'mask') }
      end
      if @model.is_a?(Raw::RBFModel)
        kernel = z.nil? ? 'rbfgridcalc2v' : 'rbfgridcalc3v'
      else
        raise ArgumentError, 'IDW grids require two dimensions' unless z.nil?

        kernel = 'idwgridcalc2v'
      end
      flat = mask ? Raw.public_send("#{kernel}subset", @model, *axes, mask) : Raw.public_send(kernel, @model, *axes)
      nodes = @scalar ? flat : flat.each_slice(flat.size / total).to_a
      nodes.each_index { |i| nodes[i] = nil unless mask[i] } if mask
      rows = nodes.each_slice(x.size)
      z.nil? ? rows.to_a : rows.each_slice(y.size).to_a
    end
  end

  # A callable interpolant. Cubic splines use natural boundary conditions.
  #
  # @example Interpolate a measurement halfway between knots
  #   curve = Alglib.spline([0, 1, 2], [1, 3, 5])
  #   curve.call(1.5) # => 4.0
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
  def self.interpolate_scattered(points, values, method: :shepard, power: 2.0, radius: nil, layers: nil, trend: nil)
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
    case trend
    when nil then nil
    when :zero then Raw.idwbuildersetzeroterm(builder)
    when :constant then Raw.idwbuildersetconstterm(builder)
    else Raw.idwbuildersetuserterm(builder, Arguments.number!(trend, 'trend'))
    end
    Raw.idwbuildersetpoints(builder, samples)
    model, report = Raw.idwfit(builder)
    [model && ScatteredInterpolant.new(model, inputs, scalar: scalar), report]
  end

  class RadialBasisFunction < ScatteredInterpolant
    # Return the native RBF model format version.
    def version = Raw.rbfgetmodelversion(@model)

    # Return dimensions, weights, centers, polynomial terms and model version in a hash.
    def parameters
      inputs, outputs, weights, centers, polynomial, version = Raw.rbfunpack(@model)
      { inputs: inputs, outputs: outputs, weights: weights, centers: centers, polynomial: polynomial, version: version }
    end

    # Use the accelerated RBF evaluator for one point with the tolerance configured during fitting.
    def fast_call(point)
      values = Raw.rbffastcalc(@model, Arguments.vector!(point, 'point', size: @dimensions))
      raise FloatDomainError, 'interpolation produced a nonfinite value' unless values.all?(&:finite?)

      @scalar ? values.first : values
    end

    # Return values and the Jacobian, optionally followed by the Hessians.
    def derivatives(point, second: false)
      point = Arguments.vector!(point, 'point', size: @dimensions)
      Arguments.boolean!(second, 'second')
      second ? Raw.rbfhess(@model, point) : Raw.rbfdiff(@model, point)
    end
  end

  # Fit a radial basis function to point rows and scalar or vector observations. Return the model and
  # report.
  def self.fit_rbf(points, values, method: :thin_plate, penalty: 0.0, radius: nil, layers: 4,
                   scales: nil, trend: :linear, fast_tolerance: nil, tolerance: nil, max_iterations: nil,
                   basis: nil, support: nil)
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
    unless fast_tolerance.nil?
      Raw.rbfsetfastevaltol(model, Arguments.positive!(fast_tolerance, 'fast_tolerance'))
    end
    unless tolerance.nil?
      raise ArgumentError, 'tolerance requires a version 3 kernel' unless %i[thin_plate biharmonic multiquadric].include?(method)

      Raw.rbfsetv3tol(model, Arguments.positive!(tolerance, 'tolerance'))
    end
    if !basis.nil? || !support.nil?
      raise ArgumentError, 'basis and support require :hierarchical' unless method == :hierarchical

      unless basis.nil?
        code = { gaussian: 0, compact: 1 }.fetch(basis) { raise ArgumentError, 'unknown RBF basis' }
        Raw.rbfsetv2bf(model, code)
      end
      Raw.rbfsetv2supportr(model, Arguments.nonnegative!(support, 'support')) unless support.nil?
    end
    unless max_iterations.nil?
      raise ArgumentError, 'max_iterations requires :hierarchical' unless method == :hierarchical

      Raw.rbfsetv2its(model, Arguments.integer!(max_iterations, 'max_iterations', min: 1))
    end
    report = Raw.rbfbuildmodel(model)
    solver_result(RadialBasisFunction.new(model, inputs, scalar: scalar), report)
  end

  def self.scattered_samples(points, values)
    points = Arguments.matrix!(points, 'points')
    values = ArrayInput.array(values)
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
