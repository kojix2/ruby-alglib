# frozen_string_literal: true

require 'alglib'

# The objective measures squared distances from the point (2, -1).
point, report, checks = Alglib.minimize_lbfgs([5, 3], check_gradient: 1e-4) do |x, y|
  value = (x - 2)**2 + 3 * (y + 1)**2
  gradient = [2 * (x - 2), 6 * (y + 1)]
  [value, gradient]
end
raise "Solver stopped with code #{report.terminationtype}" unless point
raise 'Check the gradient' if checks.report.badgradsuspected
raise 'Unexpected minimum' unless point.map { |v| v.round(4) } == [2, -1]

p point
