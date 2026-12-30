# frozen_string_literal: true

require 'alglib'

# Rows are proportional, so one singular component represents the whole matrix.
matrix = [[1, 2], [2, 4], [3, 6]]
svd, report = Alglib.svd(matrix)
raise 'SVD did not converge' unless report.success?

scale = svd.singular_values.first
left = svd.u.transpose.first
right = svd.vt.first
approximation = left.map { |u| right.map { |v| scale * u * v } }
error = matrix.flatten.zip(approximation.flatten).map { |x, y| (x - y).abs }.max
raise 'Reconstruction error too large' unless error < 1e-10

puts "Dominant singular value #{scale.round(4)}, maximum error #{error}"
