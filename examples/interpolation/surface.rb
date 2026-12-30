# frozen_string_literal: true

require 'alglib'

# The first row is y = 0. Columns follow the x coordinates.
x = [0, 1, 2]
y = [0, 2]
grid = [[0, 1, 2], [4, 5, 6]]
surface = Alglib.spline_2d(x, y, grid, method: :bilinear)
snapshot = Alglib.dump_interpolant(surface)
restored = Alglib.load_interpolant(snapshot)
value = restored.call(1.5, 1)
raise 'Unexpected grid orientation' unless (value - 3.5).abs < 1e-10

puts "Interpolated value #{value}"
