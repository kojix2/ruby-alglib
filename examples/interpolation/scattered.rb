# frozen_string_literal: true

require 'alglib'

# A plane sampled away from a regular grid.
points = [[0, 0], [2, 0], [0, 3], [2, 3], [1, 1], [0.5, 2.5]]
heights = points.map { |x, y| 2 * x - y + 1 }
model, report = Alglib.fit_rbf(points, heights, trend: :linear)
raise "RBF fit failed with code #{report.terminationtype}" unless model

# The mask advances along x first. Omitted nodes become nil.
grid = model.grid([0, 1], [0, 2], mask: [true, false, true, true])
raise 'Unexpected masked grid' unless grid[0][1].nil? && (grid[1][1] - 1).abs < 1e-6

p grid
