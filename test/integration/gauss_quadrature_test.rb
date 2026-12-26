# frozen_string_literal: true

require_relative '../test_helper'

class GaussQuadratureTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_gauss_rules_for_standard_weights
    assert_rule RAW.gqgenerategausslegendre(4), 2.0, 2.0 / 3, degree: 2
    assert_rule RAW.gqgenerategaussjacobi(4, 1, 0), 2.0, -2.0 / 3
    assert_rule RAW.gqgenerategausslaguerre(4, 1), 1.0, 2.0
    assert_rule RAW.gqgenerategausshermite(4), Math.sqrt(Math::PI), Math.sqrt(Math::PI) / 2, degree: 2
  end

  def test_gauss_rules_built_from_a_recurrence
    alpha, beta = legendre_recurrence(5)
    assert_rule RAW.gqgeneraterec(alpha, beta, 2.0, 4), 2.0, 2.0 / 3, degree: 2
    lobatto = RAW.gqgenerategausslobattorec(alpha, beta, 2.0, -1, 1, 4)
    assert_rule lobatto, 2.0, 2.0 / 3, degree: 2
    assert_in_delta(-1, lobatto[1].first, 1e-10)
    assert_in_delta 1, lobatto[1].last, 1e-10

    radau = RAW.gqgenerategaussradaurec(alpha, beta, 2.0, -1, 4)
    assert_rule radau, 2.0, 2.0 / 3, degree: 2
    assert_in_delta(-1, radau[1].first, 1e-10)
    assert_raise(ArgumentError) { RAW.gqgeneraterec([], [], 2.0, 4) }
    assert_equal [-1, [], []], RAW.gqgeneraterec([], [], 2.0, 0)
  end

  def test_kronrod_rules_and_the_precomputed_legendre_table
    alpha, beta = legendre_recurrence(8)
    assert_kronrod RAW.gkqgeneraterec(alpha, beta, 2.0, 7), 7
    assert_kronrod RAW.gkqgenerategaussjacobi(7, 0, 0), 7
    assert_kronrod RAW.gkqgenerategausslegendre(15), 15
    calculated = RAW.gkqlegendrecalc(15)
    assert_kronrod calculated, 15
    nodes, kronrod, gauss, epsilon = RAW.gkqlegendretbl(15)
    assert_operator epsilon, :>, 0
    assert_kronrod [1, nodes, kronrod, gauss], 15
    assert_in_delta calculated[1].first, nodes.first, 1e-10
    assert_equal(-1, RAW.gkqgeneraterec([], [], 2.0, 6).first)
    assert_raise(ArgumentError) { RAW.gkqgeneraterec([0], [0], 2.0, 7) }
  end

  private

  def legendre_recurrence(length)
    [Array.new(length, 0), Array.new(length) { |n| n.zero? ? 0 : n**2.0 / (4 * n**2 - 1) }]
  end

  def assert_rule(rule, mass, moment, degree: 1)
    info, nodes, weights = rule
    assert_equal 1, info
    assert_equal nodes.size, weights.size
    assert_in_delta mass, weights.sum, 1e-10
    assert_in_delta moment, nodes.zip(weights).sum { |x, weight| x**degree * weight }, 1e-10
  end

  def assert_kronrod(rule, n)
    info, nodes, kronrod, gauss = rule
    assert_equal [n, n, n], [nodes.size, kronrod.size, gauss.size]
    assert_rule [info, nodes, kronrod], 2.0, 2.0 / 3, degree: 2
    assert_rule [info, nodes, gauss], 2.0, 2.0 / 3, degree: 2
  end
end
