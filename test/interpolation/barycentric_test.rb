# frozen_string_literal: true

require_relative '../test_helper'

class PolynomialTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  X = [0, 1, 2, 3, 4, 5, 6, 7].freeze

  def test_barycentric_construction_derivatives_and_unpacking
    model = RAW.barycentricbuildxyw([0, 1, 2], [1, 4, 9], [1, -2, 1])
    assert_kind_of RAW::BarycentricInterpolant, model
    assert_in_delta 2.25, RAW.barycentriccalc(model, 0.5), 1e-10
    assert_vector [2.25, 3.0], RAW.barycentricdiff1(model, 0.5)
    assert_vector [2.25, 3.0, 2.0], RAW.barycentricdiff2(model, 0.5)

    x, y, weights = RAW.barycentricunpack(model)
    assert_vector [0, 1, 2], x
    assert_vector [1, 4, 9], y
    assert_vector [1, -2, 1], weights.map { |w| w / weights.first }
    rebuilt = RAW.barycentricbuildxyw(x, y, weights)
    assert_in_delta model.call(1.5), rebuilt.call(1.5), 1e-10
  end

  def test_floater_hormann_and_linear_transforms
    model = RAW.barycentricbuildfloaterhormann([0, 1, 2, :unused], [1, 4, 9], 2, 3)
    assert_in_delta 6.25, model.call(1.5), 1e-10
    RAW.barycentriclintransx(model, 2, 1)
    RAW.barycentriclintransy(model, 3, -2)
    assert_in_delta 25, model.call(0.5), 1e-10
  end

  def test_polynomial_builders_and_direct_grid_evaluation
    order = 4
    grids = {
      eqdist: Array.new(order) { |i| 2.0 * i / (order - 1) },
      cheb1: Array.new(order) { |i| 1 + Math.cos(Math::PI * (i + 0.5) / order) },
      cheb2: Array.new(order) { |i| 1 + Math.cos(Math::PI * i / (order - 1)) }
    }

    assert_in_delta 2.25, RAW.polynomialbuild([0, 1, 2], [1, 4, 9]).call(0.5), 1e-10
    grids.each do |grid, nodes|
      values = nodes.map { |x| (x + 1)**2 } + [:unused]
      model = RAW.public_send("polynomialbuild#{grid}", 0.0, 2.0, values, order)
      assert_in_delta 2.25, model.call(0.5), 1e-10, grid.to_s
      assert_in_delta 2.25, RAW.public_send("polynomialcalc#{grid}", 0.0, 2.0, values, 0.5, order),
                      1e-10, grid.to_s
    end
  end

  def test_power_and_chebyshev_coefficients_round_trip
    power = [1, 2, 1]
    model = RAW.polynomialpow2bar(power, 2.0, 0.5)
    assert_in_delta 4, model.call(2.5), 1e-10
    assert_vector power, RAW.polynomialbar2pow(model, 2.0, 0.5)

    chebyshev = [1.5, 2, 0.5]
    model = RAW.polynomialcheb2bar(chebyshev, -1, 1)
    assert_in_delta 2.25, model.call(0.5), 1e-10
    assert_vector power, RAW.polynomialbar2pow(model)
    assert_vector chebyshev, RAW.polynomialbar2cheb(model, -1, 1)
  end

  def test_polynomial_and_rational_fits_with_and_without_constraints
    values = X.map { |x| (x + 1)**2 }
    weights = X.map { |x| x + 1 }
    model, report = RAW.polynomialfit(X, values, 3)
    assert_fit model, report, RAW::PolynomialFitReport
    model, report = RAW.polynomialfitwc(X, values, weights, [0], [1], [0], 3)
    assert_fit model, report, RAW::PolynomialFitReport
    assert_in_delta 1.0, model.call(0), 1e-10

    line = X.map { |x| 1 + 2 * x }
    model, report = RAW.barycentricfitfloaterhormann(X, line, 4)
    assert_fit model, report, RAW::BarycentricFitReport, expected: 4.0
    assert_operator report.dbest, :>=, 0
    model, report = RAW.barycentricfitfloaterhormannwc(X, line, weights, [0], [1], [0], 4)
    assert_fit model, report, RAW::BarycentricFitReport, expected: 4.0
    assert_in_delta 1.0, model.call(0), 1e-10
  end

  def test_mismatched_inputs_and_constraints_are_rejected
    assert_raise(ArgumentError) { RAW.polynomialbuild([0, 1], [1]) }
    assert_raise(ArgumentError) { RAW.barycentricbuildxyw([0, 1], [1, 2], [1]) }
    assert_raise(ArgumentError) { RAW.polynomialfitwc([0, 1], [1, 2], [1, 1], [0], [1], [], 2) }
  end

  private

  def assert_fit(model, report, type, expected: 6.25)
    assert_kind_of type, report
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 0, report.rmserror, 1e-8
    assert_in_delta expected, model.call(1.5), 1e-8
  end

  def assert_vector(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |left, right| assert_in_delta left, right, 1e-10 }
  end
end
