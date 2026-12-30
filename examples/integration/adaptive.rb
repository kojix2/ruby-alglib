# frozen_string_literal: true

require 'alglib'

# Integral of 1/sqrt(x) on [0, 1]. The endpoint power at zero is -1/2.
area, report = Alglib.integrate(0, 1, singularities: [-0.5, 0], distances: true) do |_x, from_left, _from_right|
  1.0 / Math.sqrt(from_left)
end
raise "Integration failed with code #{report.terminationtype}" unless area
raise 'Unexpected integral' unless (area - 2).abs < 1e-7

puts "Integral #{area}"
