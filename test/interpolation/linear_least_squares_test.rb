# frozen_string_literal: true

require_relative '../test_helper'

class LinearLeastSquaresTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  X = [0, 1, 2, 3].freeze
  DESIGN = X.map { |x| [1.0, x.to_f].freeze }.freeze
  OBSERVED = X.map { |x| 3.0 + 2.0 * x }.freeze

  def test_linear_fit_reports_coefficients_and_parameter_uncertainties
    coefficients, report = RAW.lsfitlinear(OBSERVED, DESIGN)

    assert_coefficients [3, 2], coefficients
    assert_kind_of RAW::LSFitReport, report
    assert_equal 1, report.terminationtype
    assert_operator report.taskrcond, :>, 0.0
    assert_in_delta 0.0, report.rmserror, 1e-10
    assert_in_delta 0.0, report.avgerror, 1e-10
    assert_in_delta 0.0, report.avgrelerror, 1e-10
    assert_in_delta 0.0, report.maxerror, 1e-10
    assert_in_delta 0.0, report.wrmserror, 1e-10
    assert_in_delta 1.0, report.r2, 1e-10
    assert_equal [2, 2], report.covpar.map(&:length)
    assert_equal 2, report.errpar.length
    assert_equal 4, report.errcurve.length
    assert_equal 4, report.noise.length
    assert_kind_of Integer, report.iterationscount
    assert_kind_of Integer, report.varidx
  end

  def test_weighted_fit_uses_weights_and_selects_the_requested_prefix
    observations = OBSERVED.take(3) + [100.0, nil]
    weights = [1, 3, 2, 0, nil]
    matrix = DESIGN.map { |row| row + [nil] } + [nil]

    coefficients, report = RAW.lsfitlinearw(observations, weights, matrix, 4, 2)
    assert_coefficients [3, 2], coefficients
    assert_equal 1, report.terminationtype
    assert_in_delta 0.0, report.wrmserror, 1e-10
    assert_operator report.rmserror, :>, 40.0
    coefficients, = RAW.lsfitlinear(OBSERVED + [nil], DESIGN + [nil], 4)
    assert_coefficients [3, 2], coefficients
  end

  def test_constrained_fits_preserve_the_linear_equality
    constraints = [[1, 0, 1]]
    coefficients, report = RAW.lsfitlinearc(OBSERVED, DESIGN, constraints)
    assert_coefficients [1, 20.0 / 7], coefficients
    assert_equal 1, report.terminationtype

    weights = [1.0, 2.0, 3.0, 0.0]
    numerator = X.each_index.sum { |i| X[i] * (OBSERVED[i] - 1) * weights[i]**2 }
    denominator = X.each_index.sum { |i| X[i]**2 * weights[i]**2 }
    coefficients, report = RAW.lsfitlinearwc(OBSERVED, weights, DESIGN, constraints + [nil], nil, nil, 1)
    assert_coefficients [1, numerator / denominator], coefficients
    assert_equal 1, report.terminationtype

    coefficients, report = RAW.lsfitlinearc(OBSERVED, DESIGN, [[1, 0, 1], [1, 0, 2]])
    assert_equal [], coefficients
    assert_equal(-3, report.terminationtype)
  end

  def test_invalid_input_shapes_raise_ruby_exceptions
    assert_raise(ArgumentError) { RAW.lsfitlinear([1], DESIGN) }
    assert_raise(ArgumentError) { RAW.lsfitlinearw(OBSERVED, [1], DESIGN) }
    assert_raise(ArgumentError) { RAW.lsfitlinearc(OBSERVED, DESIGN, [[1, 0]]) }
    assert_raise(ArgumentError) { RAW.lsfitlinear([], []) }
  end

  private

  def assert_coefficients(expected, actual)
    assert_equal expected.length, actual.length
    expected.zip(actual).each { |value, coefficient| assert_in_delta value, coefficient, 1e-9 }
  end
end
