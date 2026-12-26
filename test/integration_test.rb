# frozen_string_literal: true

require_relative 'test_helper'

class IntegrationTest < Test::Unit::TestCase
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

  def test_smooth_integration_and_width_limited_integration
    integral, report = Alglib.integrate(Math::PI, 0, &Math.method(:sin))
    assert_in_delta(-2, integral, 1e-10)
    assert_kind_of RAW::AutoGKReport, report
    assert_equal 1, report.terminationtype
    assert_operator report.nfev, :>, 0

    state = RAW.autogksmoothw(0, 1, 0.2)
    RAW.autogkintegrate(state, ->(x, _left, _right) { x * x })
    integral, width_report = RAW.autogkresults(state)
    assert_in_delta 1.0 / 3, integral, 1e-10
    assert_operator width_report.nintervals, :>=, 5
  end

  def test_integrable_singularity_at_left_endpoint
    state = RAW.autogksingular(0, 1, -0.5, 0)
    RAW.autogkintegrate(state, ->(_x, left, _right) { 1.0 / Math.sqrt(left) })
    integral, report = RAW.autogkresults(state)
    assert_in_delta 2, integral, 1e-10
    assert_equal 1, report.terminationtype
  end

  def test_integrator_can_be_driven_one_step_at_a_time
    state = RAW.autogksmooth(0, 1)
    assert_kind_of RAW::AutoGKState, state
    assert_raise(RuntimeError) { RAW.autogkresults(state) }
    assert_raise(ArgumentError) { RAW.autogkiteration(state, 0.0) }
    query = RAW.autogkiteration(state)
    assert_raise(ArgumentError) { RAW.autogkiteration(state) }
    while query
      x, left, right = query
      assert_in_delta x, left, 1e-14
      assert_in_delta 1 - x, right, 1e-14
      query = RAW.autogkiteration(state, x)
    end
    assert_nil RAW.autogkiteration(state)
    assert_in_delta 0.5, RAW.autogkresults(state).first, 1e-10
  end

  def test_callback_exception_is_preserved_and_the_request_can_be_retried
    state = RAW.autogksmooth(0, 1)
    exception = Class.new(StandardError).new('retry this sample')
    actual = assert_raise(exception.class) do
      RAW.autogkintegrate(state, lambda { |_x, _left, _right|
        assert_raise(RuntimeError) { RAW.autogkiteration(state) }
        raise exception
      })
    end
    assert_same exception, actual
    RAW.autogkintegrate(state, ->(x, _left, _right) { x })
    assert_in_delta 0.5, RAW.autogkresults(state).first, 1e-10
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
