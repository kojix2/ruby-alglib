# frozen_string_literal: true

require_relative '../test_helper'

class ClusteringTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  POINTS = [[0, 0], [0, 2], [10, 0], [10, 2]].freeze

  def test_distance_matrix_supports_multiple_metrics_and_prefixes
    points = [[0, 0, nil], [3, 4, nil], nil]
    { 0 => 4.0, 1 => 7.0, 2 => 5.0 }.each do |metric, expected|
      assert_equal [[0.0, expected], [expected, 0.0]], RAW.clusterizergetdistances(points, metric, 2, 2)
    end
  end

  def test_hierarchical_report_and_cluster_cuts
    state = RAW.clusterizercreate
    assert_kind_of RAW::ClusterizerState, state
    RAW.clusterizersetpoints(state, POINTS, 2)
    RAW.clusterizersetahcalgo(state, 0)
    report = RAW.clusterizerrunahc(state)
    assert_kind_of RAW::AHCReport, report
    assert_equal 1, report.terminationtype
    assert_equal 4, report.npoints
    assert_equal [0, 1, 2, 3], report.p.sort
    assert_equal [2, 2, 2], report.z.map(&:size)
    assert_equal [2, 2, 2], report.pz.map(&:size)
    assert_equal [6, 6, 6], report.pm.map(&:size)
    assert_in_delta Math.hypot(10, 2), report.mergedist.last, 1e-12
    reference = RReference.evaluate(<<~R, points: POINTS)
      tree <- hclust(dist(points), method = "complete")
      groups <- cutree(tree, k = 2)
      list(heights = tree$height, same_cluster = outer(groups, groups, "=="))
    R
    assert_equal reference.fetch('heights').size, report.mergedist.size
    reference.fetch('heights').zip(report.mergedist).each { |expected, actual| assert_in_delta expected, actual, 1e-12 }

    assignments, tree = RAW.clusterizergetkclusters(report, 2)
    assert_partition assignments
    assert_equal reference.fetch('same_cluster'), assignments.map { |left| assignments.map { |right| left == right } }
    assert_equal [4, 5], tree.sort
    count, split_assignments, tree_indices = RAW.clusterizerseparatedbydist(report, 3.0)
    assert_equal 2, count
    assert_equal assignments, split_assignments
    assert_equal tree, tree_indices
  end

  def test_supplied_distance_triangle_is_reusable_and_skips_ignored_entries
    distances = RAW.clusterizergetdistances(POINTS)
    state = RAW.clusterizercreate
    [true, false].each do |upper|
      triangular = distances.each_with_index.map do |row, i|
        row.each_with_index.map { |d, j| (upper ? j > i : j < i) ? d : nil }
      end
      RAW.clusterizersetdistances(state, triangular, upper)
      RAW.clusterizersetahcalgo(state, 0)
      assert_in_delta Math.hypot(10, 2), RAW.clusterizerrunahc(state).mergedist.last, 1e-12
      RAW.clusterizersetahcalgo(state, 1)
      assert_in_delta 10.0, RAW.clusterizerrunahc(state).mergedist.last, 1e-12
    end
    assert_raise(ArgumentError) { RAW.clusterizersetdistances(state, [[nil, -1], [nil, nil]], true) }
    assert_in_delta 10.0, RAW.clusterizerrunahc(state).mergedist.last, 1e-12
  end

  def test_correlation_cut_and_invalid_algorithm_combinations
    points = [[0, 1, 2, 3], [0, 2, 4, 6], [3, 2, 1, 0], [6, 4, 2, 0]]
    state = RAW.clusterizercreate
    RAW.clusterizersetpoints(state, points, 10)
    report = RAW.clusterizerrunahc(state)
    count, assignments, = RAW.clusterizerseparatedbycorr(report, 0.8)
    assert_equal 2, count
    assert_partition assignments
    RAW.clusterizersetahcalgo(state, 4)
    assert_equal(-5, RAW.clusterizerrunahc(state).terminationtype)
    assert_operator RAW.clusterizerrunkmeans(state, 2).terminationtype, :<, 0
  end

  def test_kmeans_state_seed_and_legacy_output_layout
    state = RAW.clusterizercreate
    RAW.clusterizersetpoints(state, POINTS)
    RAW.clusterizersetseed(state, 357)
    RAW.clusterizersetkmeanslimits(state, 3, 50)
    RAW.clusterizersetkmeansinit(state, 2)
    report = RAW.clusterizerrunkmeans(state, 2)
    assert_kind_of RAW::KMeansReport, report
    assert_equal [1, 4, 2, 2], [report.terminationtype, report.npoints, report.nfeatures, report.k]
    assert_equal [[0.0, 1.0], [10.0, 1.0]], report.c.sort
    assert_in_delta 4.0, report.energy, 1e-12
    assert_operator report.iterationscount, :>, 0
    assert_partition report.cidx
    assert_equal report.cidx, RAW.clusterizerrunkmeans(state, 2).cidx

    info, centers, group = RAW.kmeansgenerate([[0], [2], [10], [12]], 2, 3)
    assert_equal 1, info
    assert_equal 1, centers.size
    assert_equal [1.0, 11.0], centers.first.sort
    assert_partition group
  end

  def test_ruby_clustering_returns_flat_assignments
    observations = [[0, 0], [0, 2], [10, 0], [10, 2]]
    kmeans, report = Alglib.k_means(observations, clusters: 2, seed: 0)
    assert_operator report.terminationtype, :>, 0
    assert_equal [[0, 1], [10, 1]], kmeans.centers.sort
    assert_equal kmeans.assignments.first, kmeans.assignments[1]
    assert_not_equal kmeans.assignments.first, kmeans.assignments.last
    assert_equal kmeans, Alglib.k_means(observations, clusters: 2, seed: 0).first
    tree, report = Alglib.hierarchical_clustering(observations, clusters: 2, linkage: :complete)
    assert_operator report.terminationtype, :>, 0
    assert_equal 4, tree.assignments.size
    assert_equal 2, tree.dendrogram_nodes.size
    assert_equal [4, 5], tree.dendrogram_nodes
    assert_raise(ArgumentError) { Alglib.k_means(observations, clusters: 5) }
    assert_raise(ArgumentError) { Alglib.k_means(observations, clusters: 2, seed: -1) }
  end

  def test_clustering_reports_unrepresentable_distances_and_centers
    point = Float::MAX
    result, report = Alglib.hierarchical_clustering([[point], [-point], [1]], clusters: 2)
    assert_nil result
    assert_equal(-8, report.terminationtype)

    result, report = Alglib.k_means([[point], [point]], clusters: 1, seed: 0)
    assert_nil result
    assert_equal(-8, report.terminationtype)
    assert_empty report.c
    assert_empty report.cidx
  end

  private

  def assert_partition(assignments)
    assert_equal [0, 1], assignments.uniq.sort
    assert_equal assignments[0], assignments[1]
    assert_equal assignments[2], assignments[3]
    assert_not_equal assignments[0], assignments[2]
  end
end
