# frozen_string_literal: true

require 'alglib'

points = [[0, 0], [0, 2], [10, 0], [10, 2]]
clusters, report = Alglib.k_means(points, clusters: 2, initialization: :kmeans_plus_plus, seed: 42)
raise "Clustering failed with code #{report.terminationtype}" unless clusters

# Cluster numbers can be permuted. Compare which rows occur together.
groups = points.group_by.with_index { |_point, i| clusters.assignments[i] }
raise 'Wrong partition' unless groups.values.sort == points.each_slice(2).to_a

groups.each { |id, members| puts "Center #{clusters.centers[id]} represents #{members}" }
