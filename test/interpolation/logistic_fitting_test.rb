# frozen_string_literal: true

require_relative '../test_helper'

class LogisticFittingTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  X = [0.0] + Array.new(35) { |i| 10.0**(-2.0 + i / 10.0) }

  def test_evaluates_four_and_five_parameter_models
    assert_in_delta 8.0, RAW.logisticcalc4(0, 8, 2, 3, 2), 1e-12
    assert_in_delta 2.0, RAW.logisticcalc4(0, 8, -2, 3, 2), 1e-12
    assert_in_delta 5.0, RAW.logisticcalc4(3, 8, 2, 3, 2), 1e-12
    assert_in_delta 3.5, RAW.logisticcalc5(3, 8, 2, 3, 2, 2), 1e-12
    assert_in_delta 3.5, RAW.logisticcalc5(0, 8, 0, 3, 2, 2), 1e-12
    assert_raise(RuntimeError) { RAW.logisticcalc4(-1, 8, 2, 3, 2) }
  end

  def test_fits_the_four_parameter_model_with_optional_endpoint_constraints
    y = X.map { |x| model(x, 8.0, 1.5, 2.4, 2.0) }
    coefficients, report = RAW.logisticfit4(X, y)
    assert_fit 4, coefficients, report, y
    coefficients, report = RAW.logisticfit4ec(X + [nil], y, 8.0, nil, X.length)
    assert_fit 4, coefficients, report, y
    assert_in_delta 8.0, coefficients.first, 1e-12

    coefficients, report = RAW.logisticfit45x(X, y, 8.0, 2.0, true, 0, 1e-10, 2)
    assert_fit 5, coefficients, report, y
    assert_equal 1.0, coefficients.last
    assert_in_delta 2.0, coefficients[3], 1e-12
  end

  def test_fits_asymmetric_logistic_models
    y = X.map { |x| model(x, 7.0, 1.3, 2.0, 0.5, 1.7) }
    coefficients, report = RAW.logisticfit5(X, y)
    assert_fit 5, coefficients, report, y, error: 0.02
    coefficients, report = RAW.logisticfit5ec(X, y, 7.0, 0.5)
    assert_fit 5, coefficients, report, y, error: 0.03
    assert_in_delta 7.0, RAW.logisticcalc5(0, *coefficients), 1e-12
    assert_in_delta 0.5, RAW.logisticcalc5(1e20, *coefficients), 1e-10
  end

  private

  def model(x, a, b, c, d, g = 1.0)
    d + (a - d) / (1.0 + (x / c)**b)**g
  end

  def assert_fit(parameter_count, coefficients, report, expected, error: 2e-5)
    assert_equal parameter_count, coefficients.length
    assert_kind_of RAW::LSFitReport, report
    assert_operator report.iterationscount, :>, 0
    assert_in_delta 1.0, report.r2, [error**2 / 10, 1e-8].max
    residuals = X.zip(expected).map { |x, y| (y - model(x, *coefficients)).abs }
    assert_operator residuals.max, :<, error
    assert_in_delta residuals.max, report.maxerror, 1e-12
    assert_in_delta Math.sqrt(residuals.sum { |r| r**2 } / residuals.size), report.rmserror, 1e-12
  end
end
