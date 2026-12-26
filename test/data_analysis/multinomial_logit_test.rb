# frozen_string_literal: true

require_relative '../test_helper'

class MultinomialLogitTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_pack_and_process_return_normalized_class_probabilities
    model = RAW.mnlpack([[1, 0, nil], [-1, 0, nil], nil], 1, 3)
    assert_kind_of RAW::LogitModel, model
    assert_equal [[[1.0, 0.0], [-1.0, 0.0]], 1, 3], RAW.mnlunpack(model)

    expected = softmax(1.5)
    assert_probabilities expected, model.call([1.5])
    assert_probabilities expected, RAW.mnlprocessi(model, [1.5, nil])
    assert_probabilities expected, RAW.mnlprocess(model, [1.5])
    buffer = [nil, nil, nil, :tail]
    assert_same buffer, RAW.mnlprocess(model, [1.5], buffer)
    assert_probabilities expected, buffer.take(3)
    assert_equal :tail, buffer.last
  end

  def test_training_distinguishes_three_classes_and_returns_failure_codes
    samples = [-6, 0, 6].each_with_index.flat_map do |center, label|
      Array.new(5) { |i| [center + i * 0.2 - 0.4, label] }
    end
    status, model, report = RAW.mnltrainh(samples + [nil], 3, samples.length)
    assert_equal 1, status
    assert_kind_of RAW::MNLReport, report
    assert_operator report.ngrad, :>, 0
    assert_operator report.nhess, :>, 0
    [-6, 0, 6].each_with_index do |x, label|
      assert_operator model.call([x])[label], :>, 0.9
    end
    assert_equal [-1, nil], RAW.mnltrainh([[1, 0]], 3).take(2)
    assert_equal [-2, nil], RAW.mnltrainh([[1, 0], [2, 1], [3, 7]], 3).take(2)
  end

  def test_metrics_match_independently_calculated_classification_errors
    model = RAW.mnlpack([[1, 0], [-1, 0]])
    samples = [[1, 0], [-1, 1], [2, 1]]
    residuals = samples.flat_map do |x, target|
      softmax(x).each_with_index.map { |value, label| value - (label == target ? 1 : 0) }
    end
    mean_cross_entropy = samples.sum { |x, label| -Math.log2(softmax(x)[label]) } / samples.length
    mean_relative_error = samples.sum { |x, label| 1.0 - softmax(x)[label] } / samples.length

    assert_in_delta mean_cross_entropy, RAW.mnlavgce(model, samples + [nil], 3), 1e-12
    assert_in_delta 1.0 / 3, RAW.mnlrelclserror(model, samples), 1e-12
    assert_equal 1, RAW.mnlclserror(model, samples)
    assert_in_delta Math.sqrt(residuals.sum { |r| r**2 } / residuals.size), RAW.mnlrmserror(model, samples), 1e-12
    assert_in_delta residuals.sum(&:abs) / residuals.size, RAW.mnlavgerror(model, samples), 1e-12
    assert_in_delta mean_relative_error, RAW.mnlavgrelerror(model, samples), 1e-12
    assert_raise(ArgumentError) { RAW.mnlavgce(model, [[1, Float::NAN]]) }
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

  def test_logistic_regression_keeps_the_report_when_cholesky_overflows
    limit = Float::MAX
    model, report = Alglib.fit_logistic_regression([[limit], [limit], [-limit], [-limit]], %i[a a b b])
    assert_nil model
    assert_equal(-8, report.terminationtype)
    assert_kind_of RAW::MNLReport, report.details
  end

  private

  def softmax(x)
    weights = [Math.exp(x), Math.exp(-x), 1.0]
    weights.map { |weight| weight / weights.sum }
  end

  def assert_probabilities(expected, actual)
    assert_equal expected.size, actual.size
    assert_in_delta 1.0, actual.sum, 1e-12
    expected.zip(actual).each { |value, result| assert_in_delta value, result, 1e-12 }
  end
end
