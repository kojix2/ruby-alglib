# frozen_string_literal: true

require_relative '../../test_helper'

class ConjugateGradientTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_analytic_and_finite_difference_modes
    state = RAW.mincgcreate([0, 0, nil], 2)
    assert_kind_of RAW::MinCGState, state
    configure(state)
    RAW.mincgoptguardgradient(state, 1e-4)
    RAW.mincgoptguardsmoothness(state)
    RAW.mincgoptimize(state, method(:value_and_gradient))
    point, report = RAW.mincgresults(state)
    assert_kind_of RAW::MinCGReport, report
    assert_solution(point, report)
    guard = RAW.mincgoptguardresults(state)
    assert_false guard.badgradsuspected
    RAW.mincgoptguardnonc1test0results(state).each { |detail| assert_kind_of RAW::OptGuardNonC1Test0Report, detail }
    RAW.mincgoptguardnonc1test1results(state).each { |detail| assert_kind_of RAW::OptGuardNonC1Test1Report, detail }

    state = RAW.mincgcreatef([0, 0], 1e-5)
    configure(state)
    request = RAW.mincgiteration(state)
    assert_equal :value, request.first
    while request
      kind, point = request
      reply = value_and_gradient(point).first if kind == :value
      request = RAW.mincgiteration(state, kind == :progress ? nil : reply)
    end
    output = [nil, nil, :tail]
    point, report = RAW.mincgresultsbuf(state, output)
    assert_same output, point
    assert_equal :tail, point.last
    assert_solution(point, report)
  end

  def test_restart_and_termination_from_progress
    state = RAW.mincgcreate([0, 0])
    configure(state)
    RAW.mincgrestartfrom(state, [0.25, 0])
    reports = []
    RAW.mincgoptimize(state, method(:value_and_gradient), lambda do |point, value|
      reports << [point, value]
      RAW.mincgrequesttermination(state)
    end)
    assert_not_empty reports
    assert_equal 8, RAW.mincgresults(state).last.terminationtype
  end

  private

  def configure(state)
    RAW.mincgsetcond(state, 1e-8, 0.0, 1e-8, 150)
    RAW.mincgsetxrep(state, true)
    RAW.mincgsetstpmax(state, 0.0)
    RAW.mincgsetscale(state, [1.0, 0.5])
    RAW.mincgsetprecscale(state)
    RAW.mincgsetprecdiag(state, [2.0, 2.0])
    RAW.mincgsetprecdefault(state)
    RAW.mincgsetcgtype(state, 1)
    RAW.mincgsuggeststep(state, 0.25)
  end

  def value_and_gradient(point)
    x = point[0] - 2
    y = point[1] + 3
    [x**2 + y**2, [2 * x, 2 * y]]
  end

  def assert_solution(point, report)
    assert_in_delta 2.0, point[0], 1e-5
    assert_in_delta(-3.0, point[1], 1e-5)
    assert_operator report.terminationtype, :>, 0
    assert_operator report.nfev, :>, 0
  end
end
