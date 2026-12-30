# frozen_string_literal: true

require 'alglib'
require 'numo/narray/alt'

# Solve two systems with the same coefficients, one per column.
a = Numo::DFloat[[3, 1], [1, 2]]
b = Numo::DFloat[[9, 18], [8, 16]]
x, report = Alglib.solve_linear(a, b, output: :numo)
raise "Solve failed with code #{report.terminationtype}" unless x

residual = Alglib.multiply(a, x, output: :numo) - b
raise 'Unexpected residual' unless residual.abs.max < 1e-10

p x
