# frozen_string_literal: true

require_relative '../test_helper'

class LinearConstraintsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_analytic_and_finite_difference_modes
    state = RAW.minbleiccreate([0, 0, nil], 2)
    assert_kind_of RAW::MinBLEICState, state
    configure(state)
    RAW.minbleicoptguardgradient(state, 1e-4)
    RAW.minbleicoptguardsmoothness(state)
    RAW.minbleicoptimize(state, method(:value_and_gradient))
    point, report = RAW.minbleicresults(state)
    assert_kind_of RAW::MinBLEICReport, report
    assert_solution(point, report)
    guard = RAW.minbleicoptguardresults(state)
    assert_false guard.badgradsuspected
    RAW.minbleicoptguardnonc1test0results(state).each { |detail| assert_kind_of RAW::OptGuardNonC1Test0Report, detail }
    RAW.minbleicoptguardnonc1test1results(state).each { |detail| assert_kind_of RAW::OptGuardNonC1Test1Report, detail }

    state = RAW.minbleiccreatef([0, 0], 1e-5)
    configure(state)
    request = RAW.minbleiciteration(state)
    assert_equal :value, request.first
    while request
      kind, point = request
      reply = value_and_gradient(point).first if kind == :value
      request = RAW.minbleiciteration(state, kind == :progress ? nil : reply)
    end
    output = [nil, nil, :tail]
    point, report = RAW.minbleicresultsbuf(state, output)
    assert_same output, point
    assert_equal :tail, point.last
    assert_solution(point, report)
  end

  def test_restart_and_termination_from_progress
    state = RAW.minbleiccreate([0, 0])
    configure(state)
    RAW.minbleicrestartfrom(state, [0.25, 0])
    reports = []
    RAW.minbleicoptimize(state, method(:value_and_gradient), lambda do |point, value|
      reports << [point, value]
      RAW.minbleicrequesttermination(state)
    end)
    assert_not_empty reports
    assert_equal 8, RAW.minbleicresults(state).last.terminationtype
  end

  private

  def configure(state)
    RAW.minbleicsetcond(state, 1e-8, 0.0, 1e-8, 150)
    RAW.minbleicsetxrep(state, true)
    RAW.minbleicsetstpmax(state, 0.0)
    RAW.minbleicsetscale(state, [1.0, 0.5])
    RAW.minbleicsetprecscale(state)
    RAW.minbleicsetprecdiag(state, [2.0, 2.0])
    RAW.minbleicsetprecdefault(state)
    RAW.minbleicsetbc(state, [-10, -10], [1, 10])
    RAW.minbleicsetlc(state, [[1, -1, 1], [1, 0, 0]], [-1, 1])
    RAW.minbleicsetbarrierwidth(state, 0.1)
    RAW.minbleicsetbarrierdecay(state, 0.5)
  end

  def value_and_gradient(point)
    x = point[0] - 2
    y = point[1] + 3
    [x**2 + y**2, [2 * x, 2 * y]]
  end

  def assert_solution(point, report)
    assert_in_delta 0.0, point[0], 1e-5
    assert_in_delta(-1.0, point[1], 1e-5)
    assert_operator report.terminationtype, :>, 0
    assert_operator report.nfev, :>, 0
  end
end
