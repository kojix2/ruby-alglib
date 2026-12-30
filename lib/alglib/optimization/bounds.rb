# frozen_string_literal: true

module Alglib
  module OptimizationBounds
    module_function

    def normalize(lower, upper, size)
      lower = vector(lower, size, -Float::INFINITY, 'lower bounds')
      upper = vector(upper, size, Float::INFINITY, 'upper bounds')
      lower.zip(upper).each do |lo, hi|
        if lo > hi || lo == Float::INFINITY || hi == -Float::INFINITY
          raise ArgumentError, 'lower bounds must not exceed upper bounds or force an infinite value'
        end
      end
      [lower, upper]
    end

    def vector(values, size, default, name)
      return Array.new(size, default) if values.nil?
      values = ArrayInput.array(values)
      raise ArgumentError, "#{name} must be an array of length #{size}" unless values.is_a?(Array)

      bounds = values.map { |value| value.nil? ? default : value }
      Arguments.vector!(bounds, name, size: size, infinite: true)
    end
    private_class_method :vector
  end
  private_constant :OptimizationBounds
end
