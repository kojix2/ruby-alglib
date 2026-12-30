# frozen_string_literal: true

require 'alglib'

# The unconstrained minimum lies outside the permitted rectangle.
point, report = Alglib.minimize_bounded([0, 0], lower: [-1, -1], upper: [1, 1], diff_step: 1e-5) do |x, y|
  (x - 3)**2 + (y + 0.5)**2
end
raise "Solver stopped with code #{report.terminationtype}" unless point
raise 'Expected a minimum on the right edge' unless (point[0] - 1).abs < 1e-5 && (point[1] + 0.5).abs < 1e-5

p point
