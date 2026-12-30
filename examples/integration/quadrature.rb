# frozen_string_literal: true

require 'alglib'

# Three Gauss–Legendre nodes integrate powers up to degree five exactly on [-1, 1].
rule = Alglib.gauss_quadrature(3)
(0..5).each do |degree|
  integral = rule.integrate { |x| x**degree }
  expected = degree.even? ? 2.0 / (degree + 1) : 0.0
  raise "Error for degree #{degree}" unless (integral - expected).abs < 1e-10

  puts "Integral of x^#{degree} = #{integral.round(6)}"
end
