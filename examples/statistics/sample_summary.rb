# frozen_string_literal: true

require 'alglib'

measurements = [1, 2, 3, 4, 5]
moments = Alglib.sample_moments(measurements)
squares = measurements.map { |v| v**2 }
rank_correlation = Alglib.correlation(measurements, squares, method: :spearman)
raise 'Unexpected mean' unless moments.fetch('mean') == 3
raise 'Expected identical ranks' unless (rank_correlation - 1).abs < 1e-10

puts "Sample variance #{moments.fetch('variance')}, Spearman correlation #{rank_correlation}"
