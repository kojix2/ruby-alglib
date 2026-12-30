# frozen_string_literal: true

require 'alglib'

# Two loads on the same system only need one factorization.
matrix = [[4, 2], [2, 5]]
factor = Alglib.lu(matrix)
[[8, 12], [6, 7]].each do |load|
  solution, report = factor.solve(load, original: matrix)
  raise "Solve failed with code #{report.terminationtype}" unless solution

  residual = Alglib.multiply(matrix, solution).zip(load).map { |a, b| (a - b).abs }.max
  raise 'Unexpected residual' unless residual < 1e-10

  puts "Load #{load} gives #{solution} with residual #{residual}"
end
