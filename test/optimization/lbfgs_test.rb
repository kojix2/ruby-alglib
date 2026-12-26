# frozen_string_literal: true

require_relative '../test_helper'

class OptimizationTest < Test::Unit::TestCase
  def test_raw_optimizer_with_analytic_gradient
    raw = Alglib::Raw
    state = raw.minlbfgscreate(2, [5, -6])
    assert_kind_of Alglib::Raw::MinLBFGSState, state
    raw.minlbfgssetcond(state, 1e-8, 0, 0, 100)
    raw.minlbfgsoptimize(state, method(:value_and_gradient))
    assert_solution(*raw.minlbfgsresults(state))

    raw.minlbfgsrestartfrom(state, [-7, 4])
    raw.minlbfgsoptimize(state, method(:value_and_gradient))
    assert_solution(*raw.minlbfgsresults(state))
  end

  def test_ruby_optimizer_with_finite_differences_and_progress
    evaluations = []
    point, report = Alglib.minimize_lbfgs([5, -6], diff_step: 1e-5,
                                         progress: ->(x, value) { evaluations << [x, value] }) do |x|
      value_and_gradient(x).first
    end
    assert_solution(point, report)
    assert_not_empty evaluations
    assert_in_delta 0.0, evaluations.last.last, 1e-8
  end

  def test_ruby_exception_is_preserved_and_state_can_be_restarted
    raw = Alglib::Raw
    state = raw.minlbfgscreate(2, [5, -6])
    callback_error = Class.new(StandardError)
    original = callback_error.new('objective failed')
    raised = assert_raise(callback_error) do
      raw.minlbfgsoptimize(state, ->(_x) { raise original })
    end
    assert_same original, raised
    assert_raise(RuntimeError) { raw.minlbfgsresults(state) }
    assert_raise(RuntimeError) { raw.minlbfgsoptimize(state, method(:value_and_gradient)) }
    raw.minlbfgsrestartfrom(state, [5, -6])
    raw.minlbfgsoptimize(state, method(:value_and_gradient))
    assert_solution(*raw.minlbfgsresults(state))
  end

  def test_gradient_length_and_reentrant_use_are_checked
    raw = Alglib::Raw
    state = raw.minlbfgscreate(2, [5, -6])
    assert_raise(ArgumentError) { raw.minlbfgsoptimize(state, ->(_x) { [1, [0]] }) }
    raw.minlbfgsrestartfrom(state, [5, -6])
    raw.minlbfgsoptimize(state, lambda { |x|
      assert_raise(RuntimeError) { raw.minlbfgsrestartfrom(state, [0, 0]) }
      value_and_gradient(x)
    })
    assert_solution(*raw.minlbfgsresults(state))
  end

  def test_optimizer_can_be_stopped_from_a_progress_callback
    raw = Alglib::Raw
    state = raw.minlbfgscreate(2, [5, -6])
    raw.minlbfgssetxrep(state, true)
    raw.minlbfgsoptimize(state, method(:value_and_gradient), lambda { |_x, _value|
      raw.minlbfgsrequesttermination(state)
    })
    assert_equal 8, raw.minlbfgsresults(state).last.fetch(:terminationtype)
  end

  private

  def value_and_gradient(x)
    a = x[0] - 2
    b = x[1] + 3
    [a**2 + 2 * b**2, [2 * a, 4 * b]]
  end

  def assert_solution(point, report)
    assert_in_delta 2, point[0], 1e-5
    assert_in_delta(-3, point[1], 1e-5)
    assert_operator report.fetch(:terminationtype), :>, 0
    assert_operator report.fetch(:nfev), :>, 0
  end
end
