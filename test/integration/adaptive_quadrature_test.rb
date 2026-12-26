# frozen_string_literal: true

require_relative '../test_helper'

class AdaptiveQuadratureTest < Test::Unit::TestCase
  RAW = Alglib::Raw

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

  def test_nonpolynomial_integral_matches_r
    lower, upper = -0.7, 2.1
    expected = RReference.evaluate(
      'integrate(function(x) exp(-x^2) * cos(7 * x), lower, upper, rel.tol = 1e-12)$value',
      lower: lower, upper: upper
    )
    value, report = Alglib.integrate(lower, upper) { |x| Math.exp(-x**2) * Math.cos(7 * x) }
    assert_equal 1, report.terminationtype
    assert_in_delta expected, value, 1e-10
  end

  def test_ruby_integrate_requires_finite_endpoints
    assert_raise(ArgumentError) { Alglib.integrate(0, Float::INFINITY) { |x| x } }
  end

  def test_nonfinite_integrand_values_raise_on_the_first_evaluation
    [Float::NAN, Float::INFINITY, -Float::INFINITY].each do |sample|
      count = 0
      assert_raise(ArgumentError) do
        Alglib.integrate(0, 1) do
          count += 1
          flunk('invalid sample was accepted') if count > 1
          sample
        end
      end
      assert_equal 1, count
    end
  end

  def test_numerical_overflow_returns_a_failed_report
    calls = 0
    integral, report = Alglib.integrate(0, 2) do
      calls += 1
      flunk('quadrature continued refining a nonfinite estimate') if calls > 100
      Float::MAX
    end
    assert_nil integral
    assert_equal(-8, report.terminationtype)
    assert_equal calls, report.nfev

    state = RAW.autogksingular(0, 4, 0, 0)
    RAW.autogkintegrate(state, ->(*) { Float::MAX })
    value, report = RAW.autogkresults(state)
    assert_nil value
    assert_equal(-8, report.terminationtype)
  end

  def test_integrator_can_be_driven_one_step_at_a_time
    state = RAW.autogksmooth(0, 1)
    assert_kind_of RAW::AutoGKState, state
    assert_raise(RuntimeError) { RAW.autogkresults(state) }
    assert_raise(ArgumentError) { RAW.autogkiteration(state, 0.0) }
    query = RAW.autogkiteration(state)
    assert_raise(ArgumentError) { RAW.autogkiteration(state) }
    assert_raise(ArgumentError) { RAW.autogkiteration(state, Float::INFINITY) }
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
end
