# frozen_string_literal: true

require_relative '../test_helper'

class LinearRegressionTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_affine_builds_and_reports_covariance_and_cross_validation_errors
    rows = [0, 1, 2].product([0, 1, 2]).map { |x, y| [x, y, 4 + 2 * x - 3 * y] }
    model, report = RAW.lrbuild(rows.map { |row| row + [nil] } + [nil], 9, 2)
    assert_kind_of RAW::LinearModel, model
    assert_kind_of RAW::LRReport, report
    assert_coefficients [2.0, -3.0, 4.0], RAW.lrunpack(model)
    assert_in_delta 20.0, model.call([5, -2]), 1e-9
    assert_equal [3, 3, 3], report.c.map(&:size)
    %i[rmserror avgerror avgrelerror cvrmserror cvavgerror cvavgrelerror].each do |metric|
      assert_in_delta 0.0, report.public_send(metric), 1e-9, metric
    end

    data = [[0, 1.0], [1, 2.2], [2, 2.8], [3, 4.1], [4, 5.1]]
    model, report = RAW.lrbuild(data)
    reference = RReference.evaluate(<<~R, data: data)
      fit <- lm(data[, 2] ~ data[, 1])
      loo <- residuals(fit) / (1 - hatvalues(fit))
      list(coefficients = unname(rev(coef(fit))), cv_rmse = sqrt(mean(loo^2)))
    R
    assert_coefficients reference.fetch('coefficients'), RAW.lrunpack(model)
    assert_in_delta reference.fetch('cv_rmse'), report.cvrmserror, 1e-10
    residuals = data.each_index.map do |index|
      training = data.each_with_index.reject { |_, i| i == index }.map(&:first)
      reduced, = RAW.lrbuild(training)
      reduced.call([data[index][0]]) - data[index][1]
    end
    assert_in_delta Math.sqrt(residuals.sum { |error| error**2 } / data.size), report.cvrmserror, 1e-10
  end

  def test_weighted_builds_use_standard_deviation_and_can_constrain_the_intercept
    data = Array.new(8) { |x| [x, 3.0 + 2.0 * x] } + [[4.0, 150.0]]
    deviations = Array.new(8, 1.0) + [1e6]
    weighted, = RAW.lrbuilds(data, deviations)
    coefficients = RAW.lrunpack(weighted)
    assert_coefficients [2.0, 3.0], coefficients
    reference = RReference.evaluate(
      'unname(rev(coef(lm(data[, 2] ~ data[, 1], weights = 1 / deviations^2))))',
      data: data, deviations: deviations
    )
    assert_coefficients reference, coefficients

    through_origin = [[0, 0], [1, 2], [2, 4], [3, 6], [4, 8]]
    unweighted_model, = RAW.lrbuildz(through_origin)
    assert_coefficients [2.0, 0.0], RAW.lrunpack(unweighted_model)
    weighted_model, = RAW.lrbuildzs(through_origin + [[4.0, -50.0]], [1, 1, 1, 1, 1, 1e6])
    assert_coefficients [2.0, 0.0], RAW.lrunpack(weighted_model)
    assert_raise(ArgumentError) { RAW.lrbuilds(data, deviations.take(2)) }
  end

  def test_pack_prediction_and_error_metrics
    model = RAW.lrpack([2, 1, :tail], 1)
    assert_equal [2.0, 1.0], RAW.lrunpack(model)
    assert_in_delta 7.0, RAW.lrprocess(model, [3, nil]), 1e-12
    assert_in_delta 3.0, RAW.lrpack([3]).call([]), 1e-12

    samples = [[0, 2], [1, 3], [2, 0], nil]
    assert_in_delta Math.sqrt(26.0 / 3), RAW.lrrmserror(model, samples, 3), 1e-12
    assert_in_delta 2.0, RAW.lravgerror(model, samples, 3), 1e-12
    assert_in_delta 0.25, RAW.lravgrelerror(model, samples, 3), 1e-12
    assert_raise(ArgumentError) { RAW.lrprocess(model, []) }
    assert_raise(ArgumentError) { RAW.lrbuild([[1, 2], [3, 4]]) }
  end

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

  def test_ruby_regression_retains_a_report_when_training_overflows
    limit = Float::MAX
    [
      [[[0], [1], [2], [3]], [limit, limit, -limit, -limit]],
      [[[limit], [limit], [-limit], [-limit]], [0, 0, 1, 1]]
    ].each do |features, targets|
      model, report = Alglib.fit_linear_regression(features, targets)
      assert_nil model
      assert_kind_of RAW::LRReport, report
      assert_false report.success?
    end
  end

  def test_prediction_signals_overflow_after_successful_training
    model, report = Alglib.fit_linear_regression([[0], [1], [2], [3]], [0, 2, 4, 6])
    assert_true report.success?
    assert_in_delta 8, model.predict([4]), 1e-10
    assert_raise(FloatDomainError) { model.predict([Float::MAX]) }
  end

  private

  def assert_coefficients(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |value, coefficient| assert_in_delta value, coefficient, 1e-8 }
  end
end
