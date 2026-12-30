# frozen_string_literal: true

require 'alglib'

# The slopes 2x let a Hermite spline reproduce x² exactly.
curve = Alglib.spline([0, 1, 2], [0, 1, 4], method: :hermite, derivatives: [0, 2, 4])
height, slope, = Alglib.spline_derivatives(curve, 1.5)
area = Alglib.integrate_spline(curve, 0, 2)
raise 'Unexpected slope' unless (slope - 3).abs < 1e-10
raise 'Unexpected area' unless (area - 8.0 / 3).abs < 1e-10

puts "Height #{height}, slope #{slope}, area #{area.round(5)}"
