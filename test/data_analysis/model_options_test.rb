# frozen_string_literal: true

require_relative '../test_helper'

class ModelOptionsTest < Test::Unit::TestCase
  X = (-5..5).map { |v| [v] }.freeze
  Y = X.flatten.freeze

  def test_neighbors_and_search
    tree = Alglib.kd_tree(X, tags: Y.map(&:to_s))
    copy = Alglib::KDTree.from_h(tree.to_h)
    assert_equal tree.nearest([1], count: 2), copy.nearest([1], count: 2)
    model, = Alglib.fit_knn(X, Y, neighbors: 1)
    other = model.with_neighbors(2)
    assert_equal(-4.5, other.call([-5]))
    assert_equal(-5, model.call([-5]))
    assert_equal 0, model.errors(X, Y).rms
    assert_operator other.errors(X, Y).rms, :>, 0
  end

  def test_forest_and_clustering
    forest, = Alglib.fit_random_forest(X, Y, variables: 0.5, split: :midpoint, seed: 7)
    prediction = forest.predict([1])
    assert_operator forest.compress!, :>, 0
    assert_in_delta prediction, forest.predict([1]), 0.01
    result, = Alglib.k_means(X, clusters: 2, initialization: :kmeans_plus_plus, seed: 1)
    assert_equal 2, result.first.size
  end

  def test_network_parameters_and_training
    model, = Alglib.fit_neural_network(X, Y, hidden: [], method: :lbfgs, output_bounds: [-6, 6])
    assert_equal [1, 1], model.layers
    assert_false model.classifier?
    assert_equal 2, model.weight_count
    params = model.parameters
    assert_equal model.predict_many(X), model.with_parameters(**params).predict_many(X)
    params[:layers].first.first[:weights].clear
    assert_raise(ArgumentError) { model.with_parameters(**params) }
    assert_equal 1, model.parameters[:layers].first.first[:weights].size
    assert_not_nil model.cross_validate(X, Y, folds: 2, method: :lbfgs).first
    assert_equal [0, 1, 0], Alglib::NeuralNetwork.activation(0)
    single, = Alglib.fit_neural_network(X, Y, method: :early_stopping, validation: [X, Y], hidden: [])
    assert_predicate single.call([0]), :finite?
    ensemble, _, oob = Alglib.fit_neural_network(X, Y, hidden: [], ensemble: 2, method: :lm)
    assert_not_nil oob
    assert_false ensemble.classifier?
    assert_equal [1, 1], ensemble.dimensions.take(2)
  end

  def test_sparse_training_and_evaluation
    sparse = Alglib.sparse_matrix(X)
    %i[regression classification].each do |task|
      y = task == :regression ? Y : Y.map { |v| v.negative? ? :low : :high }
      model, = Alglib.fit_neural_network(sparse, y, task: task, hidden: [])
      assert_in_delta model.loss(X, y), model.loss(sparse, y), DELTA
      assert_in_delta model.errors(X, y).rms, model.errors(sparse, y).rms, DELTA
      assert_in_delta model.loss(sparse, y), model.loss_derivatives(sparse, y).first, DELTA
    end
    assert_raise(ArgumentError) { Alglib.fit_neural_network(sparse, Y, method: :lm) }
  end

  def test_time_series_options
    series = Alglib.ssa([2] * 10, window: 4, components: [[0.5]] * 4, memory_limit: 1024, power_up: 2)
    assert_in_delta 2, series.last_window.first.last, DELTA
    tracks = [[[1, 0], [0.8, 0.2]], [[0, 1], [0.3, 0.7]]]
    matrix, = Alglib.fit_markov_chain(tracks, regularization: 0, constraints: { matrix: [[1, 0, 0, 0]], upper: [0.6] })
    assert_in_delta 0.6, matrix[0][0], DELTA
  end

  def test_split_errors
    split = Alglib.decision_split_errors([3, 1, 4, 2], %i[b a b a])
    assert_equal %i[a a b b], split.labels
    assert_equal 2.5, split.threshold
    assert_equal 0, split.cv_rms
  end
end
