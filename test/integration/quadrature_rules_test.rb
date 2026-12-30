# frozen_string_literal: true

require_relative '../test_helper'

class QuadratureRulesTest < Test::Unit::TestCase
  def test_adaptive_options
    integral, = Alglib.integrate(0, 1, singularities: [-0.5, 0], distances: true) { |_x, left, _right| 1 / Math.sqrt(left) }
    assert_in_delta 2, integral, DELTA
    integral, = Alglib.integrate(0, 1, max_width: 0.1) { |x| x**2 }
    assert_in_delta 1.0 / 3, integral, DELTA
    assert_raise(ArgumentError) { Alglib.integrate(0, 1, singularities: [-1, 0]) { 1 } }
  end

  def test_standard_rules
    %i[legendre jacobi].product([true, false]).each do |family, kronrod|
      rule = Alglib.gauss_quadrature(7, family: family, kronrod: kronrod)
      assert_in_delta 2.0 / 3, rule.integrate { |x| x**2 }, DELTA
      assert_equal kronrod, !rule.gauss_weights.nil?
    end
    assert_in_delta Math.sqrt(Math::PI), Alglib.gauss_quadrature(4, family: :hermite).weights.sum, DELTA
    assert_in_delta 1, Alglib.gauss_quadrature(4, family: :laguerre).weights.sum, DELTA
    assert_raise(ArgumentError) { Alglib.gauss_quadrature(6, kronrod: true) }
  end

  def test_recurrence
    beta = Array.new(8) { |n| n.zero? ? 0 : n**2.0 / (4 * n**2 - 1) }
    { gauss: [], kronrod: [], radau: [-1], lobatto: [-1, 1] }.each do |method, endpoints|
      rule = Alglib.quadrature_from_recurrence(7, alpha: [0] * 8, beta: beta, mass: 2, method: method, endpoints: endpoints)
      assert_in_delta 2.0 / 3, rule.integrate { |x| x**2 }, DELTA
    end
  end
end
