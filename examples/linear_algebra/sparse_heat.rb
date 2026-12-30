# frozen_string_literal: true

require 'alglib'

# Five interior temperatures between fixed ends at 0 and 60 degrees.
# Each interior value is the average of its two neighbors.
n = 5
entries = []
n.times do |i|
  entries << [i, i, 2]
  entries << [i, i - 1, -1] if i.positive?
  entries << [i, i + 1, -1] if i + 1 < n
end
matrix = Alglib.sparse_from_entries(n, n, entries)
rhs = [0, 0, 0, 0, 60]
temperatures, report = Alglib.solve_sparse(matrix, rhs, method: :cg, preconditioner: :diagonal)
raise "CG stopped with code #{report.terminationtype}" unless temperatures
raise 'Expected a linear profile' unless temperatures.map { |v| v.round(5) } == [10, 20, 30, 40, 50]

p temperatures.map { |v| v.round(2) }
