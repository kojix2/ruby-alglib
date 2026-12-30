# frozen_string_literal: true

require 'alglib'

# (x - 2)(x² + 1) has the coefficients below in ascending powers.
coefficients = [-2, 1, -2, 1]
roots, report = Alglib.polynomial_roots(coefficients)
raise 'Expected three roots' unless roots.size == 3

roots.each do |z|
  value = coefficients.reverse.reduce { |acc, coefficient| acc * z + coefficient }
  raise "Large residual at #{z}" unless value.abs < 1e-9

  puts Complex(z.real.round(6), z.imag.round(6))
end
puts "Maximum residual #{report.maxerr}"
