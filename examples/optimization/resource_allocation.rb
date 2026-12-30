# frozen_string_literal: true

require 'alglib'

# Maximize 3x + 2y subject to 2x + y <= 8, x + 2y <= 7 and nonnegative production.
# linear_program minimizes cost, so use negative unit profits.
capacity = { matrix: [[2, 1], [1, 2]], upper: [8, 7] }
plan, report = Alglib.linear_program([-3, -2], lower: [0, 0], constraints: capacity, method: :simplex)
raise "No production plan, code #{report.terminationtype}" unless plan

x, y = plan
profit = 3 * x + 2 * y
raise 'Unexpected profit' unless (profit - 13).abs < 1e-6

puts "Production #{plan}, total profit #{profit.round(2)}"
