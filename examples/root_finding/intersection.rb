# frozen_string_literal: true

require 'alglib'

# Solve x² + y² = 25 and y = x + 1 near (2, 3).
# Each row of the Jacobian differentiates one residual with respect to x and y.
jacobian = ->((x, y)) { [[2 * x, 2 * y], [-1, 1]] }
point, report = Alglib.solve_nonlinear([2, 3], jacobian: jacobian) do |x, y|
  [x**2 + y**2 - 25, y - x - 1]
end
raise "Root search stopped with code #{report.terminationtype}" unless point
raise 'Unexpected intersection' unless point.map { |v| v.round(5) } == [3, 4]

p point
