# frozen_string_literal: true

module Alglib
  module Arguments
    MAX_FINITE_INTEGER = Float::MAX.to_i
    private_constant :MAX_FINITE_INTEGER

    module_function

    def number!(value, name, complex: false, infinite: false)
      converted = if value.is_a?(Complex)
                    complex_double(value, infinite) if complex
                  else
                    real_double(value, infinite)
                  end
      return converted unless converted.nil?

      type = complex ? 'numeric components' : 'real numbers'
      requirement = "#{type} representable as finite doubles"
      requirement += ' or explicit infinities' if infinite
      raise ArgumentError, "#{name} must contain #{requirement}"
    end

    def real_double(value, infinite)
      return unless value.is_a?(Numeric) && value.real?
      return if (value.is_a?(Integer) || value.is_a?(Rational)) && value.abs > MAX_FINITE_INTEGER

      converted = value.is_a?(Rational) ? value.to_f : Float(value)
      converted if converted.finite? || (infinite && converted.infinite? && value.infinite?)
    end
    private_class_method :real_double

    def complex_double(value, infinite)
      real = real_double(value.real, infinite)
      imaginary = real_double(value.imag, infinite)
      Complex(real, imaginary) if real && imaginary
    end
    private_class_method :complex_double

    def vector!(values, name, size: nil, complex: false, empty: false, infinite: false)
      values = ArrayInput.array(values)
      unless values.is_a?(Array) && (empty || !values.empty?) && (size.nil? || values.size == size)
        requirement = size.nil? ? 'an array' : "an array of length #{size}"
        raise ArgumentError, "#{name} must be #{requirement}"
      end

      values.map { |value| number!(value, name, complex: complex, infinite: infinite) }
    end

    def matrix!(values, name, rows: nil, columns: nil, complex: false)
      values = ArrayInput.array(values)
      unless values.is_a?(Array) && !values.empty? && (rows.nil? || values.size == rows) &&
             values.first.is_a?(Array)
        raise ArgumentError, "#{name} must be a nonempty rectangular array#{rows && " with #{rows} rows"}"
      end

      width = columns || values.first.size
      raise ArgumentError, "#{name} must have at least one column" if width.zero?

      values.map { |row| vector!(row, "#{name} rows", size: width, complex: complex) }
    end

    # Leave dense exporters intact for kernels that validate a private native copy.
    def matrix_input(values, name)
      values = ArrayInput.prepare(values)
      values.is_a?(Array) ? matrix!(values, name) : values
    end

    def square!(values, complex: true, hermitian: false)
      matrix = matrix!(values, 'matrix', complex: complex)
      raise ArgumentError, 'matrix must be square' unless matrix.size == matrix.first.size
      if hermitian && !hermitian?(matrix)
        raise ArgumentError, 'matrix must be symmetric or Hermitian'
      end

      matrix
    end

    def hermitian?(matrix)
      matrix.each_index.all? do |i|
        (0..i).all? { |j| matrix[i][j] == matrix[j][i].conj }
      end
    end

    def rhs!(rhs, size)
      rhs = ArrayInput.array(rhs)
      if rhs.is_a?(Array) && rhs.first.is_a?(Array)
        matrix!(rhs, 'right-hand side', rows: size, complex: true)
      else
        vector!(rhs, 'right-hand side', size: size, complex: true)
      end
    end

    def sparse!(matrix, square: false)
      raise ArgumentError, 'expected a sparse matrix' unless matrix.is_a?(Raw::SparseMatrix)
      raise ArgumentError, 'matrix must be square' if square && matrix.rows != matrix.columns

      matrix
    end

    # Some sparse kernels accept only compressed rows. Preserve the caller's storage.
    def crs!(matrix, square: false)
      sparse!(matrix, square: square)
      Raw.sparseiscrs(matrix) ? matrix : Raw.sparsecopytocrs(matrix)
    end

    def indices!(indices, size)
      indices = ArrayInput.array(indices)
      unless indices.is_a?(Array) && indices.all? { |i| i.is_a?(Integer) && i.between?(0, size - 1) }
        raise ArgumentError, 'invalid index list'
      end

      indices.uniq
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
      converted = number!(value, name)
      comparable = exact_real?(value) ? value : converted
      raise ArgumentError, "#{name} must be in #{range}" unless range.cover?(comparable) && range.cover?(converted)

      converted
    end

    def exact_real?(value)
      value.is_a?(Integer) || value.is_a?(Rational) || (defined?(::BigDecimal) && value.is_a?(::BigDecimal))
    end

    def positive!(value, name)
      value = number!(value, name)
      raise ArgumentError, "#{name} must be positive at working precision" unless value.positive?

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
