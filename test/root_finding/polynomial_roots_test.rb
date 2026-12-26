# frozen_string_literal: true

require_relative '../test_helper'

class PolynomialRootsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_solver_returns_all_roots_and_the_maximum_residual
    coefficients = [-2, 1, -2, 1]
    roots, report = RAW.polynomialsolve(coefficients)
    assert_kind_of RAW::PolynomialSolverReport, report
    assert_equal 3, roots.length
    [2, Complex(0, 1), Complex(0, -1)].each do |expected|
      assert_in_delta 0.0, roots.map { |root| (expected - root).abs }.min, 1e-10
    end
    reference = RReference.evaluate('polyroot(coefficients)', coefficients: coefficients)
    assert_equal reference.length, roots.length
    reference.each { |expected| assert_in_delta 0, roots.map { |root| (expected - root).abs }.min, 1e-10 }
    residuals = roots.map do |root|
      coefficients.reverse.reduce(0) { |value, coefficient| value * root + coefficient }.abs
    end
    assert_in_delta residuals.max, report.maxerr, 1e-10
  end

  def test_ruby_polynomial_roots_uses_the_entire_polynomial
    roots, report = Alglib.polynomial_roots([2, -3, 1])
    assert_equal [1, 2], roots.map(&:real).sort
    assert_operator report.maxerr, :<, 1e-10
    assert_raise(ArgumentError) { Alglib.polynomial_roots([2, -3, 0]) }
  end

  def test_degree_selects_a_coefficient_prefix
    roots, = RAW.polynomialsolve([-6, 2, :unused], 1)
    assert_equal [Complex(3, 0)], roots
    assert_raise(ArgumentError) { RAW.polynomialsolve([7]) }
    assert_raise(ArgumentError) { RAW.polynomialsolve([-6, 2], 2) }
  end
end
