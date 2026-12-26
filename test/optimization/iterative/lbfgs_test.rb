# frozen_string_literal: true

require_relative '../../test_helper'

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

  def test_ruby_optimizer_retains_the_report_when_gradient_arithmetic_overflows
    point, report = Alglib.minimize_lbfgs([0], max_iterations: 3) { [0, [Float::MAX]] }
    assert_nil point
    assert_equal(-8, report.terminationtype)
  end

  def test_rosenbrock_minimum_matches_r
    initial = [-1.2, 1.0]
    reference = RReference.evaluate(<<~R, initial: initial)
      objective <- function(x) (1 - x[1])^2 + 100 * (x[2] - x[1]^2)^2
      gradient <- function(x) {
        d <- x[2] - x[1]^2
        c(2 * (x[1] - 1) - 400 * x[1] * d, 200 * d)
      }
      fit <- optim(initial, objective, gradient, method = "BFGS",
                   control = list(reltol = 1e-13, maxit = 500))
      list(point = fit$par, value = fit$value, status = fit$convergence)
    R

    objective = lambda do |(x, y)|
      difference = y - x**2
      [(1 - x)**2 + 100 * difference**2, [2 * (x - 1) - 400 * x * difference, 200 * difference]]
    end
    point, report = Alglib.minimize_lbfgs(initial, gradient_tolerance: 1e-8, max_iterations: 300, &objective)
    assert_equal 0, reference.fetch('status')
    assert_operator report.terminationtype, :>, 0
    assert_in_delta reference.fetch('value'), objective.call(point).first, 1e-9
    reference.fetch('point').zip(point).each { |expected, actual| assert_in_delta expected, actual, 1e-5 }
  end

  def test_ruby_exception_is_preserved_and_pending_request_can_be_retried
    raw = Alglib::Raw
    state = raw.minlbfgscreate(2, [5, -6])
    callback_error = Class.new(StandardError)
    original = callback_error.new('objective failed')
    raised = assert_raise(callback_error) do
      raw.minlbfgsoptimize(state, ->(_x) { raise original })
    end
    assert_same original, raised
    assert_raise(RuntimeError) { raw.minlbfgsresults(state) }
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
    assert_equal 8, raw.minlbfgsresults(state).last.terminationtype
  end

  def test_stepwise_optimization_and_preconditioners
    raw = Alglib::Raw
    state = raw.minlbfgscreate(2, [5, -6, nil], 2)
    raw.minlbfgssetstpmax(state, 5)
    raw.minlbfgssetscale(state, [1, 2])
    raw.minlbfgssetprecscale(state)
    raw.minlbfgssetprecdiag(state, [2, 4])
    raw.minlbfgssetpreccholesky(state, [[Math.sqrt(2), 0], [0, 2]], true)
    raw.minlbfgssetcholeskypreconditioner(state, [[2, 0], [0, 2]], true)
    raw.minlbfgssetprecdefault(state)
    raw.minlbfgssetdefaultpreconditioner(state)

    request = raw.minlbfgsiteration(state)
    assert_equal [:gradient, [5.0, -6.0]], request
    assert_raise(ArgumentError) { raw.minlbfgsiteration(state, 3) }
    while request
      kind, point = request
      assert_equal :gradient, kind
      request = raw.minlbfgsiteration(state, value_and_gradient(point))
    end

    out = [nil, nil, :tail]
    solution, report = raw.minlbfgsresultsbuf(state, out)
    assert_same out, solution
    assert_equal :tail, solution.last
    assert_kind_of raw::MinLBFGSReport, report
    assert_solution(solution, report)
  end

  def test_optimization_guard_reports_gradient_inconsistency
    raw = Alglib::Raw
    state = raw.minlbfgscreate(2, [5, -6])
    raw.minlbfgsoptguardgradient(state, 1e-4)
    raw.minlbfgsoptguardsmoothness(state, 1)
    raw.minlbfgsoptimize(state, ->(point) { [value_and_gradient(point).first, [0, 0]] })
    report = raw.minlbfgsoptguardresults(state)
    assert_kind_of raw::OptGuardReport, report
    assert_true report.badgradsuspected
    assert_equal 2, report.badgradxbase.length
    assert_equal 1, report.badgraduser.length
    assert_equal 1, report.badgradnum.length
    raw.minlbfgsoptguardnonc1test0results(state).each { |details| assert_kind_of raw::OptGuardNonC1Test0Report, details }
    raw.minlbfgsoptguardnonc1test1results(state).each { |details| assert_kind_of raw::OptGuardNonC1Test1Report, details }
    state.continuity_details.each do |details|
      assert_kind_of raw::OptGuardNonC0Report, details
      assert_false details.positive
      assert_kind_of Array, details.f
    end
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
    assert_operator report.terminationtype, :>, 0
    assert_operator report.nfev, :>, 0
  end
end
