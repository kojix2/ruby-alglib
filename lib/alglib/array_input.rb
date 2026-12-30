# frozen_string_literal: true

module Alglib
  # Shared by Ruby validation and read-only native kernels. Keep the optional
  # gem checks here so building and loading the extension require neither gem.
  module ArrayInput
    def self.prepare(value)
      if defined?(::Fiddle::MemoryView) && value.is_a?(::Fiddle::MemoryView)
        value = value.obj
        raise ArgumentError, 'released MemoryView' unless value
      end
      return value unless defined?(::Numo::NArray) && value.is_a?(::Numo::NArray)

      raise ArgumentError, 'expected an array, not a scalar' if value.ndim.zero?

      value = value.to_host unless value.host_order?
      if (value.is_a?(::Numo::DFloat) || value.is_a?(::Numo::SFloat)) &&
         value.ndim.between?(1, 2) && !value.empty? &&
         (value.contiguous? || value.fortran_contiguous?) && available?(value)
        return value
      end

      value.to_a
    end

    def self.array(value)
      return value if value.is_a?(Array)

      value = prepare(value)
      return value if value.is_a?(Array)

      unpack(value) || value
    end

    def self.output(values, format)
      return values if format == :array
      raise ArgumentError, 'output must be :array or :numo' unless format == :numo
      unless defined?(::Numo::NArray)
        raise LoadError, "output: :numo requires numo-narray-alt. Load it with require 'numo/narray/alt'"
      end
      return nil if values.nil?

      type = Arguments.complex_values?(values) ? ::Numo::DComplex : ::Numo::DFloat
      type.cast(values)
    end
  end
  private_constant :ArrayInput
end
