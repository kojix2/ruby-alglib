# frozen_string_literal: true

require 'alglib'

# T₀(x) + 2T₁(x) + 3T₂(x) = -2 + 2x + 6x².
series = [1, 2, 3]
coefficients = Alglib.chebyshev_to_power(series)
x = 0.25
value = Alglib.orthogonal_series(:chebyshev, series, x)
power_value = coefficients.reverse.reduce { |acc, coefficient| acc * x + coefficient }
raise 'The bases disagree' unless (value - power_value).abs < 1e-12

p coefficients
puts "Value at #{x} = #{value}"
