# frozen_string_literal: true

module Alglib
  # Store model type and Ruby output conventions alongside ALGLIB's text.
  def self.dump_interpolant(model)
    case model
    when Raw::Spline1DInterpolant then { type: :spline, data: Raw.spline1dserialize(model) }
    when Raw::Spline2DInterpolant then { type: :surface, data: Raw.spline2dserialize(model) }
    when Raw::BarycentricInterpolant then { type: :barycentric, data: Raw.barycentricunpack(model) }
    when ScatteredInterpolant then model.to_h
    else raise ArgumentError, 'unsupported interpolant'
    end
  end

  # Restore a callable interpolant from a trusted snapshot returned by Alglib.dump_interpolant.
  def self.load_interpolant(attributes)
    data = attributes.fetch(:data)
    case attributes.fetch(:type)
    when :spline then Raw.spline1dunserialize(data)
    when :surface then Raw.spline2dunserialize(data)
    when :barycentric
      x, y, weights = data
      interpolate_rational(x, y, weights: weights)
    when :rbf, :idw
      size = Arguments.integer!(attributes.fetch(:dimensions), 'dimensions', min: 1)
      scalar = Arguments.boolean!(attributes.fetch(:scalar), 'scalar')
      if attributes[:type] == :rbf
        RadialBasisFunction.new(Raw.rbfunserialize(data), size, scalar: scalar)
      else
        ScatteredInterpolant.new(Raw.idwunserialize(data), size, scalar: scalar)
      end
    else raise ArgumentError, 'unknown interpolant type'
    end
  end

  # Apply f(x) -> c*f(a*x+b)+d in place. Each axis and output uses [scale, offset].
  def self.transform_interpolant!(model, x: nil, y: nil, z: nil, output: nil)
    coordinates = [x, y, z].map { |pair| pair.nil? ? [1.0, 0.0] : Arguments.vector!(pair, 'axis', size: 2) }
    output = Arguments.vector!(output, 'output', size: 2) unless output.nil?
    case model
    when Raw::Spline1DInterpolant, Raw::BarycentricInterpolant
      raise ArgumentError, 'one-dimensional model' unless y.nil? && z.nil?

      if model.is_a?(Raw::Spline1DInterpolant)
        Raw.spline1dlintransx(model, *coordinates.first) if x
        Raw.spline1dlintransy(model, *output) if output
      else
        Raw.barycentriclintransx(model, *coordinates.first) if x
        Raw.barycentriclintransy(model, *output) if output
      end
    when Raw::Spline2DInterpolant
      raise ArgumentError, 'two-dimensional model' unless z.nil?

      Raw.spline2dlintransxy(model, *coordinates[0], *coordinates[1]) if x || y
      Raw.spline2dlintransf(model, *output) if output
    when Raw::Spline3DInterpolant
      Raw.spline3dlintransxyz(model, *coordinates.flatten) if x || y || z
      Raw.spline3dlintransf(model, *output) if output
    else raise ArgumentError, 'unsupported interpolant'
    end
    model
  end

  # Return polynomial coefficients and knot bounds for each spline interval or grid cell.
  def self.spline_coefficients(model)
    case model
    when Raw::Spline1DInterpolant then Raw.spline1dunpack(model)
    when Raw::Spline2DInterpolant then Raw.spline2dunpackv(model).last
    when Raw::Spline3DInterpolant then Raw.spline3dunpackv(model).last
    else raise ArgumentError, 'expected a spline'
    end
  end

  # Compute natural cubic slopes at the input knots. With second enabled, return both derivative arrays.
  def self.spline_grid_derivatives(x, y, second: false)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y', size: x.size)
    Arguments.boolean!(second, 'second')
    kernel = second ? :spline1dgriddiff2cubic : :spline1dgriddiffcubic
    Raw.public_send(kernel, x, y, nil, 2, 0.0, 2, 0.0)
  end
end
