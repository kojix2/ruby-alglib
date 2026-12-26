# frozen_string_literal: true

module Alglib
  KMeans = Struct.new(:centers, :assignments)
  HierarchicalClustering = Struct.new(:assignments, :dendrogram_nodes)

  def self.k_means(points, clusters:, seed: nil, restarts: 1, max_iterations: 0)
    Arguments.integer!(restarts, 'restarts', min: 1)
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    state = clusterizer(points, clusters)
    Raw.clusterizersetseed(state, Seeds.native(seed))
    Raw.clusterizersetkmeanslimits(state, restarts, max_iterations)
    report = Raw.clusterizerrunkmeans(state, clusters)
    result = KMeans.new(report.c, report.cidx) if report.terminationtype.positive?
    [result, report]
  end

  def self.hierarchical_clustering(points, clusters:, linkage: :complete)
    algorithm = { complete: 0, single: 1, average: 2, weighted: 3, ward: 4 }.fetch(linkage) do
      raise ArgumentError, 'unknown linkage method'
    end
    state = clusterizer(points, clusters)
    Raw.clusterizersetahcalgo(state, algorithm)
    report = Raw.clusterizerrunahc(state)
    return [nil, report] unless report.terminationtype.positive?

    [HierarchicalClustering.new(*Raw.clusterizergetkclusters(report, clusters)), report]
  end

  def self.clusterizer(points, clusters)
    points = Arguments.matrix!(points, 'points')
    Arguments.integer!(clusters, 'clusters', min: 1)
    raise ArgumentError, 'clusters cannot exceed the number of points' if clusters > points.size

    state = Raw.clusterizercreate
    Raw.clusterizersetpoints(state, points)
    state
  end
  private_class_method :clusterizer
end
