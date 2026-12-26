# frozen_string_literal: true

require_relative '../../test_helper'

class BoundConstrainedTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_analytic_and_finite_difference_modes
    state = RAW.minbccreate([0, 0, nil], 2)
    assert_kind_of RAW::MinBCState, state
    configure(state)
    RAW.minbcoptguardgradient(state, 1e-4)
    RAW.minbcoptguardsmoothness(state)
    RAW.minbcoptimize(state, method(:value_and_gradient))
    point, report = RAW.minbcresults(state)
    assert_kind_of RAW::MinBCReport, report
    assert_solution(point, report)
    guard = RAW.minbcoptguardresults(state)
    assert_false guard.badgradsuspected
    RAW.minbcoptguardnonc1test0results(state).each { |detail| assert_kind_of RAW::OptGuardNonC1Test0Report, detail }
    RAW.minbcoptguardnonc1test1results(state).each { |detail| assert_kind_of RAW::OptGuardNonC1Test1Report, detail }

    state = RAW.minbccreatef([0, 0], 1e-5)
    configure(state)
    request = RAW.minbciteration(state)
    assert_equal :value, request.first
    while request
      kind, point = request
      reply = value_and_gradient(point).first if kind == :value
      request = RAW.minbciteration(state, kind == :progress ? nil : reply)
    end
    output = [nil, nil, :tail]
    point, report = RAW.minbcresultsbuf(state, output)
    assert_same output, point
    assert_equal :tail, point.last
    assert_solution(point, report)
  end

  def test_restart_and_termination_from_progress
    state = RAW.minbccreate([0, 0])
    configure(state)
    RAW.minbcrestartfrom(state, [0.25, 0])
    reports = []
    RAW.minbcoptimize(state, method(:value_and_gradient), lambda do |point, value|
      reports << [point, value]
      RAW.minbcrequesttermination(state)
    end)
    assert_not_empty reports
    assert_equal 8, RAW.minbcresults(state).last.terminationtype
  end

  private

  def configure(state)
    RAW.minbcsetcond(state, 1e-8, 0.0, 1e-8, 150)
    RAW.minbcsetxrep(state, true)
    RAW.minbcsetstpmax(state, 0.0)
    RAW.minbcsetscale(state, [1.0, 0.5])
    RAW.minbcsetprecscale(state)
    RAW.minbcsetprecdiag(state, [2.0, 2.0])
    RAW.minbcsetprecdefault(state)
    RAW.minbcsetbc(state, [-10, -10], [1, 10])
  end

  def value_and_gradient(point)
    x = point[0] - 2
    y = point[1] + 3
    [x**2 + y**2, [2 * x, 2 * y]]
  end

  def assert_solution(point, report)
    assert_in_delta 1.0, point[0], 1e-5
    assert_in_delta(-3.0, point[1], 1e-5)
    assert_operator report.terminationtype, :>, 0
    assert_operator report.nfev, :>, 0
  end
end
