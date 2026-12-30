# frozen_string_literal: true

require 'alglib'

# Fit a quadratic to noisy measurements, then evaluate the fitted function.
times = [-2, -1, 0, 1, 2]
measurements = [5.1, 2.0, 0.9, 2.0, 5.1]
curve, = Alglib.fit_polynomial(times, measurements, degree: 2)
raise 'Fit failed' unless curve

constant, slope, curvature = Alglib.polynomial_coefficients(curve)
raise 'Expected an even, convex trend' unless slope.abs < 1e-8 && curvature.positive?

puts "At zero #{constant.round(3)}, at 1.5 #{curve.call(1.5).round(3)}"
