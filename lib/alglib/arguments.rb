# frozen_string_literal: true

module Alglib
  module Arguments
    module_function

    def number!(value, name, complex: false, infinite: false)
      valid = value.is_a?(Numeric) && (complex || value.real?)
      valid &&= value.finite? || (infinite && value.infinite?)
      unless valid
        type = complex ? 'numbers' : 'real numbers'
        raise ArgumentError, "#{name} must contain #{infinite ? type + ' or infinities' : 'finite ' + type}"
      end

      value
    end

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
      raise ArgumentError, "#{name} must be positive" unless value.positive?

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
