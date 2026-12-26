# frozen_string_literal: true

require_relative '../../test_helper'

class NonsmoothTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_nonsmooth_objective_and_constraints
    state = RAW.minnscreate([0, 0])
    assert_kind_of RAW::MinNSState, state
    RAW.minnssetbc(state, [-2, -2], [2, 2])
    RAW.minnssetlc(state, [[1, 0, 1]], [-1])
    RAW.minnssetnlc(state, 0, 1)
    RAW.minnssetscale(state, [1, 1])
    RAW.minnssetalgoags(state, 0.1, 50.0)
    RAW.minnssetcond(state, 1e-6, 3000)
    RAW.minnssetxrep(state, true)
    RAW.minnsoptimize(state, lambda { |(x, y)|
      [[(x - 1.2).abs + (y + 0.5).abs, (y - 0.5)], [[x < 1.2 ? -1 : 1, y < -0.5 ? -1 : 1], [0, 1]]]
    })
    point, report = RAW.minnsresults(state)
    assert_kind_of RAW::MinNSReport, report
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 1, point[0], 1e-4
    assert_in_delta(-0.5, point[1], 1e-4)
    assert_in_delta 0, report.lcerr, 1e-6
    assert_in_delta 0, report.nlcerr, 1e-6
    assert_operator report.nfev, :>, 0
  end

  def test_stepwise_numerical_mode_and_termination
    state = RAW.minnscreatef([0.5], 1e-5)
    RAW.minnssetbc(state, [-1], [1])
    RAW.minnssetcond(state, 1e-6, 100)
    RAW.minnssetxrep(state, true)
    RAW.minnsrestartfrom(state, [0.8])
    request = RAW.minnsiteration(state)
    assert_equal :values, request.first
    while request
      kind, point = request
      if kind == :progress
        RAW.minnsrequesttermination(state)
        request = RAW.minnsiteration(state)
      else
        request = RAW.minnsiteration(state, [point.first**2])
      end
    end
    out = [nil, :tail]
    point, report = RAW.minnsresultsbuf(state, out)
    assert_same out, point
    assert_equal :tail, point.last
    assert_equal 8, report.terminationtype
  end
end
