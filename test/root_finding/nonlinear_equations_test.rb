# frozen_string_literal: true

require_relative '../test_helper'

class NonlinearEquationsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_callback_solver_returns_solution_report_and_reuses_output_array
    state = RAW.nleqcreatelm(3, [1.0, 0.0, :unused], 2)
    assert_kind_of RAW::NLEQState, state
    assert_raise(RuntimeError) { RAW.nleqresults(state) }
    RAW.nleqsetcond(state, 1e-10, 100)
    RAW.nleqsetstpmax(state, 1.0)
    RAW.nleqsetxrep(state, true)
    progress = []
    RAW.nleqsolve(state, method(:merit), method(:jacobian), ->(x, value) { progress << [x, value] })
    assert_operator progress.size, :>, 0
    assert_equal 2, progress.first.first.size
    assert_operator progress.last.last, :<=, progress.first.last
    assert_solution [2, 3], *RAW.nleqresults(state)

    buffer = [nil, nil, :tail]
    values, report = RAW.nleqresultsbuf(state, buffer)
    assert_same buffer, values
    assert_equal :tail, values[2]
    assert_solution [2, 3], values.first(2), report
    small = []
    values, report = RAW.nleqresultsbuf(state, small)
    assert_same small, values
    assert_solution [2, 3], values, report
  end

  def test_manual_reverse_communication_validates_replies_and_supports_restart
    state = RAW.nleqcreatelm(3, [1.0, 0.0])
    RAW.nleqsetcond(state, 1e-10, 100)
    RAW.nleqsetxrep(state, true)
    request = RAW.nleqiteration(state)
    assert_equal [:merit, [1.0, 0.0]], request
    assert_raise(ArgumentError) { RAW.nleqiteration(state, -1.0) }
    request = RAW.nleqiteration(state, merit(request[1]))
    assert_equal :progress, request.first
    assert_raise(ArgumentError) { RAW.nleqiteration(state, 0.0) }

    checked_shape = false
    while request
      kind, point, = request
      value = case kind
              when :merit then merit(point)
              when :jacobian
                unless checked_shape
                  assert_raise(ArgumentError) { RAW.nleqiteration(state, [[1], [[1, 2]]]) }
                  checked_shape = true
                end
                jacobian(point)
              when :progress then nil
              end
      request = RAW.nleqiteration(state, value)
    end
    assert_true checked_shape
    assert_nil RAW.nleqiteration(state)
    assert_solution [2, 3], *RAW.nleqresults(state)

    RAW.nleqrestartfrom(state, [0.1, 0.1])
    assert_raise(RuntimeError) { RAW.nleqresults(state) }
    linear = ->((x, y)) { [[x - 4, y - 5, x + y - 9], [[1, 0], [0, 1], [1, 1]]] }
    linear_merit = ->(point) { linear.call(point).first.sum { |value| value**2 } }
    RAW.nleqsolve(state, linear_merit, linear)
    assert_solution [4, 5], *RAW.nleqresults(state)
  end

  def test_callback_errors_leave_the_request_available_for_a_retry
    state = RAW.nleqcreatelm(3, [1.0, 0.0])
    bad_merit = ->(_point) { raise KeyError, 'missing payload' }
    assert_raise_message('missing payload') { RAW.nleqsolve(state, bad_merit, method(:jacobian)) }
    reentrant = ->(_point) { RAW.nleqrestartfrom(state, [1, 1]) }
    assert_raise(RuntimeError) { RAW.nleqsolve(state, reentrant, method(:jacobian)) }
    RAW.nleqsolve(state, method(:merit), method(:jacobian))
    assert_solution [2, 3], *RAW.nleqresults(state)
  end

  def test_ruby_solver_reports_a_root_or_no_solution
    derivatives = ->((x, y)) { [[2 * x, 0], [0, 1], [1, 1]] }
    residuals = ->((x, y)) { [x**2 - 4, y - 3, x + y - 5] }
    point, report = Alglib.solve_nonlinear([1, 0], equations: 3, jacobian: derivatives, &residuals)
    assert_solution [2, 3], point, report

    point, report = Alglib.solve_nonlinear([1, 0], equations: 3, jacobian: derivatives, max_iterations: 1, &residuals)
    assert_nil point
    assert_equal 5, report.terminationtype
    assert_raise(ArgumentError) { Alglib.solve_nonlinear([1, 0], jacobian: derivatives, &residuals) }
  end

  def test_finite_residuals_with_an_unrepresentable_merit_return_a_report
    point, report = Alglib.solve_nonlinear([1], jacobian: ->(_point) { [[1]] }) { [Float::MAX] }
    assert_nil point
    assert_equal(-8, report.terminationtype)
    assert_equal 1, report.nfunc
    assert_raise(ArgumentError) do
      Alglib.solve_nonlinear([1], jacobian: ->(_point) { [[1]] }) { [Float::INFINITY] }
    end
  end

  private

  def jacobian(point)
    x, y = point
    [[x**2 - 4, y - 3, x + y - 5], [[2 * x, 0], [0, 1], [1, 1]]]
  end

  def merit(point)
    jacobian(point).first.sum { |value| value**2 }
  end

  def assert_solution(expected, actual, report)
    assert_kind_of RAW::NLEQReport, report
    assert_equal 1, report.terminationtype
    assert_operator report.iterationscount, :>, 0
    assert_operator report.nfunc, :>, 0
    assert_operator report.njac, :>, 0
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |value, got| assert_in_delta value, got, 1e-6 }
  end
end
