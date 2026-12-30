# frozen_string_literal: true

require_relative '../test_helper'

class ModelsTest < Test::Unit::TestCase
  X = (-6..6).map { |x| [x] }.freeze
  Y = X.map { |(x)| x + 1 }.freeze
  LABELS = X.map { |(x)| x.negative? ? :low : :high }.freeze

  def test_network_derivatives_and_validation
    model, = Alglib.fit_neural_network(X, Y, hidden: [])
    %i[natural squared].each do |loss|
      value, gradient = model.loss_derivatives(X, Y, loss: loss)
      second, first, hessian = model.loss_derivatives(X, Y, loss: loss, hessian: true)
      assert_in_delta value, second, DELTA
      assert_equal [2, 2], hessian.map(&:size)
      gradient.zip(first) { |a, b| assert_in_delta a, b, DELTA }
    end
    validation, = model.cross_validate(X, Y, folds: 3)
    assert_in_delta 0, validation.rmserror, 0.02
  end

  def test_regression
    [true, false].each do |intercept|
      model, = Alglib.fit_linear_regression(X, Y, intercept: intercept, deviations: [1] * X.size)
      assert_in_delta 1, model.coefficients.first, DELTA
      assert_in_delta(intercept ? 1 : 0, model.coefficients.last, DELTA)
    end
    model, = Alglib.fit_knn(X, Y, neighbors: 1)
    assert_equal Y, model.predict_many(X)
    assert_in_delta 0, model.errors(X, Y).rms, DELTA
    assert_equal Y, Alglib.linear_model([1, 1]).predict_many(X)
    assert_raise(ArgumentError) { Alglib.fit_linear_regression(X, Y, deviations: [0] * X.size) }
  end

  def test_classification
    model, = Alglib.fit_knn(X, LABELS, task: :classification, distance: :manhattan, neighbors: 1)
    assert_equal %i[low high], model.classes
    assert_equal LABELS, model.predict_many(X)
    assert_in_delta 0, model.errors(X, LABELS).classification, DELTA
    assert_raise(ArgumentError) { model.errors([[1]], [:unknown]) }
    split = Alglib.decision_split(X.flatten, LABELS)
    assert_in_delta(-0.5, split.threshold, DELTA)
    assert_equal [1, 0], split.left_probabilities
    features = X.map { |(x)| [x, x.abs] }
    direction = Alglib.fisher_discriminant(features, LABELS)
    basis = Alglib.fisher_discriminant(features, LABELS, full: true)
    assert_equal direction, basis.map(&:first)
  end

  def test_prediction_round_trips
    [
      Alglib.fit_knn(X, LABELS, task: :classification, neighbors: 1).first,
      Alglib.fit_random_forest(X, LABELS, task: :classification, trees: 12, importance: :gini, seed: 1,
                               variables: 1, subsample: 0.8).first,
      Alglib.fit_neural_network(X, Y, hidden: [], decay: 0.001, ensemble: 2).first,
      Alglib.fit_neural_network(X, Y, hidden: []).first,
      Alglib.logistic_model([[2, 1]], classes: %i[high low]),
      Alglib.linear_model([1, 1])
    ].each do |model|
      restored = Alglib::Predictor.from_h(model.to_h)
      assert_equal model.classes, restored.classes
      assert_equal model.predict_many(X), restored.predict_many(X)
      errors = restored.errors(X, model.classes ? LABELS : Y)
      assert_operator errors.rms, :>=, 0
    end
  end

  def test_distance_based_clustering
    points = [[0, 0], [1, 0], [3, 4]]
    assert_equal 7, Alglib.distance_matrix(points, distance: :manhattan)[0][2]
    distances = Alglib.distance_matrix(points)
    assert_equal 5, distances[0][2]
    clusters, = Alglib.hierarchical_clustering(distances, distance: :precomputed, threshold: 2)
    assert_equal clusters.assignments.first, clusters.assignments[1]
    assert_not_equal clusters.assignments.first, clusters.assignments.last
    assert_raise(ArgumentError) { Alglib.hierarchical_clustering(points, clusters: 2, threshold: 1) }
  end

  def test_time_series
    data = [1, 2, 3, 4].freeze
    assert_equal [1, 1.5, 2.5, 3.5], Alglib.moving_average(data, window: 2)
    assert_equal [1, 1.5, 2.25, 3.125], Alglib.exponential_moving_average(data, alpha: 0.5)
    assert_in_delta 4, Alglib.moving_average(data, window: 3, method: :linear).last, DELTA
    series = Alglib.ssa([2] * 16, window: 4, components: 1, seed: 12)
    assert_in_delta 2, series.decompose.first.first, DELTA
    assert_in_delta 2, series.forecast(2).last, DELTA
    assert_in_delta 3, series.forecast(2, values: [3] * 8, windows: 2).last, DELTA
    assert_equal 4, series.basis.first.size
    assert_equal 3, series.recurrence.size
    assert_equal 19, series.append(2).append([2, 2]).decompose.first.size
    assert_raise(ArgumentError) { Alglib.ssa(data, window: 2, components: 3) }
  end

  def test_markov_chain
    tracks = [[[1, 0], [0.8, 0.2]], [[0, 1], [0.3, 0.7]]]
    matrix, report = Alglib.fit_markov_chain(tracks, regularization: 0, fixed: { [1, 0] => 0.2 })
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 0.8, matrix[0][0], DELTA
    assert_in_delta 0.7, matrix[1][1], DELTA
  end
end
