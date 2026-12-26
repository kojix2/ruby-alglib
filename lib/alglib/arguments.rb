# frozen_string_literal: true

module Alglib
  module Arguments
    module_function

    def number!(value, name, complex: false, infinite: false)
      valid = if value.is_a?(Complex)
                complex && double_value?(value.real, infinite) && double_value?(value.imag, infinite)
              else
                value.is_a?(Numeric) && value.real? && double_value?(value, infinite)
              end
      unless valid
        type = complex ? 'numeric components' : 'real numbers'
        requirement = "#{type} representable as finite doubles"
        requirement += ' or explicit infinities' if infinite
        raise ArgumentError, "#{name} must contain #{requirement}"
      end

      value
    end

    def double_value?(value, infinite)
      return infinite && value.infinite? unless value.finite?

      value.abs <= Float::MAX && value.to_f.finite?
    end
    private_class_method :double_value?

    def vector!(values, name, size: nil, complex: false, empty: false, infinite: false)
      unless values.is_a?(Array) && (empty || !values.empty?) && (size.nil? || values.size == size)
        requirement = size.nil? ? 'an array' : "an array of length #{size}"
        raise ArgumentError, "#{name} must be #{requirement}"
      end

      values.each { |value| number!(value, name, complex: complex, infinite: infinite) }
      values
    end

    def matrix!(values, name, rows: nil, columns: nil, complex: false)
      unless values.is_a?(Array) && !values.empty? && (rows.nil? || values.size == rows) &&
             values.first.is_a?(Array)
        raise ArgumentError, "#{name} must be a nonempty rectangular array#{rows && " with #{rows} rows"}"
      end

      width = columns || values.first.size
      raise ArgumentError, "#{name} must have at least one column" if width.zero?

      values.each { |row| vector!(row, "#{name} rows", size: width, complex: complex) }
      values
    end

    def boolean!(value, name)
      raise ArgumentError, "#{name} must be true or false" unless value.equal?(true) || value.equal?(false)

      value
    end

    def integer!(value, name, min:)
      unless value.is_a?(Integer) && value >= min
        raise ArgumentError, "#{name} must be an integer greater than or equal to #{min}"
      end

      value
    end

    def in_range!(value, range, name)
      number!(value, name)
      raise ArgumentError, "#{name} must be in #{range}" unless range.cover?(value)

      value
    end

    def positive!(value, name)
      number!(value, name)
      raise ArgumentError, "#{name} must be positive at working precision" unless value.to_f.positive?

      value
    end

    def nonnegative!(value, name)
      in_range!(value, 0..Float::INFINITY, name)
    end

    def complex_values?(values)
      values.any? { |value| value.is_a?(Array) ? complex_values?(value) : value.is_a?(Complex) }
    end
  end
  private_constant :Arguments
end
