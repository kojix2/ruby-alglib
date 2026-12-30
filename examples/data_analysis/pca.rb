# frozen_string_literal: true

require 'alglib'

# Rows are observations. Both columns vary along the same line.
rows = [[1, 2], [2, 4], [3, 6], [4, 8]]
fit = Alglib.pca(rows)
fraction = fit.variances.first / fit.variances.sum
raise 'Expected a single component' unless (fraction - 1).abs < 1e-10

means = rows.transpose.map { |column| Alglib.sample_mean(column) }
centered = rows.map { |row| row.zip(means).map { |value, mean| value - mean } }
axis = fit.components.transpose.first
scores = Alglib.multiply(centered, axis)
puts "Explained variance #{(100 * fraction).round(1)}%"
p scores
