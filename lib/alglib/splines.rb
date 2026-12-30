# frozen_string_literal: true

module Alglib
  # Return the spline value and derivatives through second order. For a surface, supply both coordinates.
  def self.spline_derivatives(model, x, y = nil, component: nil)
    x = Arguments.number!(x, 'x')
    if y.nil?
      raise ArgumentError, 'component requires a surface' unless component.nil?

      return Raw.spline1ddiff(model, x)
    end
    y = Arguments.number!(y, 'y')
    return Raw.spline2ddiff2(model, x, y) if component.nil?

    Raw.spline2ddiff2vi(model, x, y, Arguments.integer!(component, 'component', min: 0))
  end

  # Compute the signed integral of a one-dimensional spline between two endpoints.
  def self.integrate_spline(model, left, right)
    Raw.spline1dintegrate(model, Arguments.number!(right, 'right')) -
      Raw.spline1dintegrate(model, Arguments.number!(left, 'left'))
  end

  # Natural cubic interpolation on a new grid, optionally with derivatives.
  def self.resample_spline(x, y, target, derivatives: 0)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y', size: x.size)
    target = Arguments.vector!(target, 'target')
    kernel = { 0 => :spline1dconvcubic, 1 => :spline1dconvdiffcubic, 2 => :spline1dconvdiff2cubic }.fetch(derivatives) do
      raise ArgumentError, 'derivatives must be 0, 1 or 2'
    end
    Raw.public_send(kernel, x, y, target, nil, nil, 2, 0.0, 2, 0.0)
  end

  # Build a bicubic Hermite surface from value, first derivative and mixed derivative grids.
  def self.hermite_surface(x, y, values, dx:, dy:, dxy:)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y')
    fields = [values, dx, dy, dxy].map { |field| grid_values(field, [y.size, x.size]) }
    components = fields.first[1]
    raise ArgumentError, 'inconsistent components' unless fields.all? { |field| field[1] == components }

    Raw.spline2dbuildhermitev(x, y, *fields.map(&:first), components)
  end

  # First derivatives along the normal axis of each specified edge. Supply
  # mixed corner derivatives when two adjacent edges are clamped.
  def self.clamped_surface(x, y, values, bottom: nil, top: nil, left: nil, right: nil, mixed: nil)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y')
    values = Arguments.matrix!(values, 'values', rows: y.size, columns: x.size)
    edges = [bottom, top, left, right].zip([x.size, x.size, y.size, y.size]).map do |edge, size|
      [1, Arguments.vector!(edge, 'edge', size: size)] unless edge.nil?
    end
    Raw.spline2dbuildclampedv(x, y, values.flatten, *edges, mixed)
  end

  # Nodes are indexed as values[y][x]. A nil node marks missing data.
  def self.spline_2d(x, y, values, method: :bicubic)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y')
    raise ArgumentError, 'unknown surface method' unless %i[bilinear bicubic].include?(method)

    flat, components, missing = grid_values(values, [y.size, x.size], allow_missing: true)
    if missing.any?
      Raw.public_send("spline2dbuild#{method}missing", x, y, flat, missing, components)
    else
      Raw.public_send("spline2dbuild#{method}v", x, y, flat, components)
    end
  end

  # Trilinear interpolation of scalar or vector nodes, indexed as values[z][y][x].
  def self.spline_3d(x, y, z, values)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y')
    z = Arguments.vector!(z, 'z')
    flat, components = grid_values(values, [z.size, y.size, x.size])
    Raw.spline3dbuildtrilinearv(x, y, z, flat, components)
  end

  def self.grid_values(values, shape, allow_missing: false)
    nodes = [ArrayInput.array(values)]
    shape.each do |length|
      nodes = nodes.flat_map do |row|
        raise ArgumentError, 'grid dimensions must match the axes' unless row.is_a?(Array) && row.size == length

        row
      end
    end
    example = nodes.find { |node| !node.nil? }
    components = example.is_a?(Array) ? example.size : 1
    flat = nodes.flat_map do |node|
      if node.nil? && allow_missing
        Array.new(components, 0.0)
      elsif example.is_a?(Array)
        Arguments.vector!(node, 'node', size: components)
      else
        Arguments.number!(node, 'node')
      end
    end
    [flat, components, nodes.map(&:nil?)]
  end
  private_class_method :grid_values

  # Resize a real grid to the requested height and width by bicubic or bilinear interpolation.
  def self.resample_grid(values, height:, width:, method: :bicubic)
    values = Arguments.matrix!(values, 'values')
    Arguments.integer!(height, 'height', min: 2)
    Arguments.integer!(width, 'width', min: 2)
    raise ArgumentError, 'unknown surface method' unless %i[bilinear bicubic].include?(method)

    Raw.public_send("spline2dresample#{method}", values, height, width)
  end

  # Resize a real volume by trilinear interpolation. Index output by depth, row and column.
  def self.resample_volume(values, depth:, height:, width:)
    [depth, height, width].each { |n| Arguments.integer!(n, 'dimension', min: 2) }
    values = ArrayInput.array(values)
    raise ArgumentError, 'expected a volume' unless values.is_a?(Array) && !values.empty?

    plane = Arguments.matrix!(values.first, 'plane')
    shape = [values.size, plane.size, plane.first.size]
    flat, components = grid_values(values, shape)
    raise ArgumentError, 'scalar values required' unless components == 1

    result = Raw.spline3dresampletrilinear(flat, *shape, depth, height, width)
    result.each_slice(width).each_slice(height).to_a
  end

  # Fit a spline surface to scattered point rows on a grid of the specified dimensions.
  def self.fit_spline_2d(points, values, grid:, penalty: 0.0, method: :block, layers: 1, area: nil, trend: nil)
    samples, inputs, outputs, = scattered_samples(points, values)
    raise ArgumentError, 'expected 2D points and [nx, ny]' unless inputs == 2 && grid.is_a?(Array) && grid.size == 2

    grid.each { |n| Arguments.integer!(n, 'grid size', min: 2) }
    penalty = Arguments.nonnegative!(penalty, 'penalty')
    builder = Raw.spline2dbuildercreate(outputs)
    if area == :auto
      Raw.spline2dbuildersetareaauto(builder)
    elsif !area.nil?
      Raw.spline2dbuildersetarea(builder, *Arguments.vector!(area, 'area', size: 4))
    end
    case trend
    when nil then nil
    when :zero then Raw.spline2dbuildersetzeroterm(builder)
    when :linear then Raw.spline2dbuildersetlinterm(builder)
    when :constant then Raw.spline2dbuildersetconstterm(builder)
    else Raw.spline2dbuildersetuserterm(builder, Arguments.number!(trend, 'trend'))
    end
    Raw.spline2dbuildersetgrid(builder, *grid)
    Raw.spline2dbuildersetpoints(builder, samples)
    case method
    when :block then Raw.spline2dbuildersetalgoblocklls(builder, penalty)
    when :naive then Raw.spline2dbuildersetalgonaivells(builder, penalty)
    when :fast then Raw.spline2dbuildersetalgofastddm(builder, Arguments.integer!(layers, 'layers', min: 1), penalty)
    else raise ArgumentError, 'unknown fitting method'
    end
    Raw.spline2dfit(builder)
  end

  class ParametricSpline
    def initialize(points, method:, parameterization:, periodic:)
      points = Arguments.matrix!(points, 'points')
      dimensions = points.first.size
      raise ArgumentError, 'expected 2D or 3D points' unless [2, 3].include?(dimensions)

      type = %i[akima catmull_rom cubic].index(method)
      scheme = %i[uniform chord centripetal].index(parameterization)
      raise ArgumentError, 'unknown spline type or parameterization' unless type && scheme

      Arguments.boolean!(periodic, 'periodic')
      @prefix = "pspline#{dimensions}"
      @model = Raw.public_send("#{@prefix}build#{'periodic' if periodic}", points, type, scheme)
    end

    # Return the coordinates of the curve at parameter t.
    def call(t) = @model.call(Arguments.number!(t, 't'))

    # Return the parameter values assigned to the original points.
    def parameters = Raw.public_send("#{@prefix}parametervalues", @model)

    # Return position, velocity and acceleration vectors at parameter t.
    def derivatives(t) = Raw.public_send("#{@prefix}diff2", @model, Arguments.number!(t, 't'))

    # Return a normalized tangent vector at parameter t.
    def tangent(t) = Raw.public_send("#{@prefix}tangent", @model, Arguments.number!(t, 't'))

    # Integrate the speed between the two parameter values.
    def arc_length(left = 0.0, right = 1.0)
      Raw.public_send("#{@prefix}arclength", @model, Arguments.number!(left, 'left'), Arguments.number!(right, 'right'))
    end
  end

  # Interpolate a sequence of 2D or 3D points as a curve with parameter range zero to one.
  def self.parametric_spline(points, method: :cubic, parameterization: :chord, periodic: false)
    ParametricSpline.new(points, method: method, parameterization: parameterization, periodic: periodic)
  end

  # Reduce a polyline and return retained points, original indices and section count.
  def self.simplify_curve(points, sections: 0, tolerance: 0.0)
    points = Arguments.matrix!(points, 'points')
    Arguments.integer!(sections, 'sections', min: 0)
    Raw.parametricrdpfixed(points, sections, Arguments.nonnegative!(tolerance, 'tolerance'))
  end

  # Approximate a sampled graph by line segments. Specify either a section count or an error tolerance.
  def self.simplify_graph(x, y, sections: nil, tolerance: nil)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y', size: x.size)
    raise ArgumentError, 'specify either sections or tolerance' if sections.nil? == tolerance.nil?

    if sections.nil?
      Raw.lstfitpiecewiselinearrdp(x, y, Arguments.nonnegative!(tolerance, 'tolerance'))
    else
      Raw.lstfitpiecewiselinearrdpfixed(x, y, Arguments.integer!(sections, 'sections', min: 1))
    end
  end
end
