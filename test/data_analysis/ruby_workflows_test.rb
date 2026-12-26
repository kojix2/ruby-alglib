# frozen_string_literal: true

require_relative '../test_helper'

class RubyDataAnalysisTest < Test::Unit::TestCase
  def test_linear_regression_exposes_coefficients_and_prediction
    features = [[-1], [0], [1], [2], [3]]
    targets = [0.3, 2.1, 4.2, 6.4, 7.9]
    model, report = Alglib.fit_linear_regression(features, targets)
    expected = RReference.evaluate(<<~R, x: features, y: targets)
      fit <- lm(y ~ x[, 1])
      list(coefficients = unname(rev(coef(fit))), prediction = unname(coef(fit)[1] + 3.5 * coef(fit)[2]))
    R

    assert_kind_of Alglib::Raw::LRReport, report
    expected.fetch('coefficients').zip(model.coefficients).each { |a, b| assert_in_delta a, b, 1e-9 }
    assert_in_delta expected.fetch('prediction'), model.predict([3.5]), 1e-9
    assert_raise(ArgumentError) { model.call([3.5, :ignored]) }
  end

  def test_logistic_regression_preserves_labels_and_reports_failure
    features = (-6..6).map { |x| [x] }
    labels = (-6..6).map { |x| x.positive? ? :high : :low }
    model, report = Alglib.fit_logistic_regression(features, labels)
    assert_equal 1, report.terminationtype
    assert_kind_of Alglib::Raw::MNLReport, report.details
    assert_equal %i[low high], model.classes
    assert_equal :high, model.predict([5])
    assert_equal :low, model.predict([-5])
    assert_in_delta 1, model.call([0]).sum, 1e-10

    model, report = Alglib.fit_logistic_regression([[0, 0], [1, 1]], %i[low high])
    assert_nil model
    assert_operator report.terminationtype, :<, 0
    assert_raise(ArgumentError) { Alglib.fit_logistic_regression(features, labels.take(2)) }
  end

  def test_random_forest_and_neural_network_train_and_predict
    features = (-8..8).map { |x| [x] }
    labels = (-8..8).map { |x| x.positive? ? 'positive' : 'nonpositive' }
    forest, report = Alglib.fit_random_forest(features, labels, task: :classification, trees: 31, seed: 0)
    assert_kind_of Alglib::Raw::DFReport, report
    assert_equal 'positive', forest.predict([6])
    assert_equal 'nonpositive', forest.predict([-6])
    duplicate, = Alglib.fit_random_forest(features, labels, task: :classification, trees: 31, seed: 0)
    assert_equal forest.call([1]), duplicate.call([1])

    targets = features.map { |(x)| 1 + 2 * x }
    network, report = Alglib.fit_neural_network(features, targets, hidden: [], step_tolerance: 1e-8, max_iterations: 0)
    assert_kind_of Alglib::Raw::MLPReport, report
    assert_in_delta 4, network.predict([1.5]), 1e-6
    assert_raise(ArgumentError) { network.predict([]) }

    classifier, = Alglib.fit_neural_network(features, labels, task: :classification, hidden: [], max_iterations: 100)
    assert_equal 'positive', classifier.predict([6])
    assert_equal 'nonpositive', classifier.predict([-6])
  end

  def test_clustering_and_pca_use_full_observations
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

    decomposition = Alglib.pca(observations)
    leading = Alglib.pca(Alglib.sparse_matrix(observations), components: 1)
    assert_equal 2, decomposition.variances.size
    assert_equal [1, 1], leading.components.map(&:size)
    assert_in_delta decomposition.variances.first, leading.variances.first, 1e-8
    assert_raise(ArgumentError) { Alglib.k_means(observations, clusters: 5) }
    assert_raise(ArgumentError) { Alglib.k_means(observations, clusters: 2, seed: -1) }
  end
end
