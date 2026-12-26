# frozen_string_literal: true

require_relative '../../test_helper'

class ActiveSetTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_box_constrained_optimization_and_restart
    lower = [-3, -5]
    upper = [1, 3]
    state = RAW.minasacreate([0, 0, nil], lower, upper, 2)
    assert_kind_of RAW::MinASAState, state
    RAW.minasasetcond(state, 1e-8, 0, 0, 100)
    RAW.minasasetalgorithm(state, 1)
    RAW.minasasetstpmax(state, 0.0)
    RAW.minasasetxrep(state, true)

    request = RAW.minasaiteration(state)
    while request
      kind, point = request
      request = RAW.minasaiteration(state, kind == :progress ? nil : value_and_gradient(point))
    end
    point, report = RAW.minasaresults(state)
    assert_kind_of RAW::MinASAReport, report
    assert_operator report.terminationtype, :>, 0
    assert_equal 1, report.activeconstraints
    assert_in_delta 1.0, point[0], 1e-6
    assert_in_delta(-3.0, point[1], 1e-6)

    RAW.minasarestartfrom(state, [0, 0], lower, [3, 3])
    progress = []
    RAW.minasaoptimize(state, method(:value_and_gradient), ->(x, _f) { progress << x })
    out = [nil, nil, :tail]
    point, report = RAW.minasaresultsbuf(state, out)
    assert_same out, point
    assert_equal :tail, out.last
    assert_not_empty progress
    assert_equal 0, report.activeconstraints
    assert_in_delta 2.0, point[0], 1e-6
    assert_in_delta(-3.0, point[1], 1e-6)
  end

  private

  def value_and_gradient(point)
    x = point[0] - 2
    y = point[1] + 3
    [x**2 + y**2, [2 * x, 2 * y]]
  end
end
