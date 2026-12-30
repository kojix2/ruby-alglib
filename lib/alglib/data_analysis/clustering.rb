# frozen_string_literal: true

module Alglib
  KMeans = Struct.new(:centers, :assignments)
  HierarchicalClustering = Struct.new(:assignments, :dendrogram_nodes)

  DISTANCES = { chebyshev: 0, manhattan: 1, euclidean: 2, pearson: 10, absolute_pearson: 11,
                cosine: 12, absolute_cosine: 13, spearman: 20, absolute_spearman: 21 }.freeze
  private_constant :DISTANCES

  # Compute the symmetric matrix of pairwise distances between input rows.
  def self.distance_matrix(points, distance: :euclidean)
    metric = DISTANCES.fetch(distance) { raise ArgumentError, 'unknown distance metric' }
    Raw.clusterizergetdistances(Arguments.matrix!(points, 'points'), metric)
  end

  # Return cluster centers and one zero-based assignment per row, together with the clustering report.
  def self.k_means(points, clusters:, seed: nil, restarts: 1, max_iterations: 0, initialization: :auto)
    Arguments.integer!(restarts, 'restarts', min: 1)
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    state = clusterizer(points, clusters)
    init = { auto: 0, random: 1, kmeans_plus_plus: 2, fast_greedy: 3 }.fetch(initialization) do
      raise ArgumentError, 'unknown k-means initialization'
    end
    Raw.clusterizersetkmeansinit(state, init) unless initialization == :auto
    Raw.clusterizersetseed(state, Seeds.native(seed))
    Raw.clusterizersetkmeanslimits(state, restarts, max_iterations)
    report = Raw.clusterizerrunkmeans(state, clusters)
    result = KMeans.new(report.c, report.cidx) if report.terminationtype.positive?
    [result, report]
  end

  # Cut a hierarchy by cluster count, distance or correlation. Return the assignments and node indices
  # with a report.
  def self.hierarchical_clustering(points, clusters: nil, linkage: :complete, distance: :euclidean,
                                   threshold: nil, correlation: nil)
    algorithm = { complete: 0, single: 1, average: 2, weighted: 3, ward: 4 }.fetch(linkage) do
      raise ArgumentError, 'unknown linkage method'
    end
    unless [clusters, threshold, correlation].compact.one?
      raise ArgumentError, 'specify exactly one of clusters, threshold, correlation'
    end
    state = clusterizer(points, clusters.nil? ? 1 : clusters, distance)
    Raw.clusterizersetahcalgo(state, algorithm)
    report = Raw.clusterizerrunahc(state)
    return [nil, report] unless report.terminationtype.positive?

    result = if !threshold.nil?
               Raw.clusterizerseparatedbydist(report, Arguments.nonnegative!(threshold, 'threshold')).drop(1)
             elsif !correlation.nil?
               Raw.clusterizerseparatedbycorr(report, Arguments.in_range!(correlation, -1..1, 'correlation')).drop(1)
             else
               Raw.clusterizergetkclusters(report, clusters)
             end
    [HierarchicalClustering.new(*result), report]
  end

  def self.clusterizer(points, clusters, distance = :euclidean)
    points = Arguments.matrix!(points, 'points')
    Arguments.integer!(clusters, 'clusters', min: 1)
    raise ArgumentError, 'clusters cannot exceed the number of points' if clusters > points.size

    state = Raw.clusterizercreate
    if distance == :precomputed
      raise ArgumentError, 'distances must be square' unless points.first.size == points.size

      Raw.clusterizersetdistances(state, points, true)
    else
      metric = DISTANCES.fetch(distance) { raise ArgumentError, 'unknown distance metric' }
      Raw.clusterizersetpoints(state, points, metric)
    end
    state
  end
  private_class_method :clusterizer
end
