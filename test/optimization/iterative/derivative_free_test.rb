# frozen_string_literal: true

require_relative '../../test_helper'

class DerivativeFreeTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_constrained_differential_evolution
    state = RAW.mindfcreate([0, 0, nil], 2)
    assert_kind_of RAW::MinDFState, state
    RAW.mindfsetbc(state, [-3, -3], [3, 3])
    RAW.mindfsetlc2dense(state, [[1, 0]], [-2], [2])
    RAW.mindfsetnlc2(state, [-Float::INFINITY], [2])
    RAW.mindfsetscale(state, [1, 1])
    RAW.mindfusetimers(state, true)
    RAW.mindfsetcondf(state, 1e-12)
    RAW.mindfsetcondfx(state, 1e-12, 1e-8)
    RAW.mindfsetseed(state, 1825)
    RAW.mindfsetalgogdemo(state, 130, 24)
    RAW.mindfsetgdemoprofilerobust(state)
    RAW.mindfsetgdemopenalty(state, 3, 10)
    RAW.mindfoptimize(state, ->((x, y)) { [(x - 0.5)**2 + (y + 1)**2, x**2] })
    point, report = RAW.mindfresults(state)
    assert_kind_of RAW::MinDFReport, report
    assert_operator report.terminationtype, :>, 0
    assert_operator report.nfev, :>, 0
    assert_in_delta 0.5, point[0], 1e-3
    assert_in_delta(-1, point[1], 1e-3)
    assert_in_delta 0, report.f, 1e-6
    assert_in_delta 0, report.lcerr, 1e-6
    assert_in_delta 0, report.nlcerr, 1e-6
    assert_operator report.timetotal, :>=, 0
  end

  def test_manual_evaluations_and_progress
    state = RAW.mindfcreate([0, 0])
    RAW.mindfsetbc(state, [-2, -2], [2, 2])
    RAW.mindfsetalgogdemofixed(state, 60, 0, 0.8, 0.7, 16)
    RAW.mindfsetgdemoprofilequick(state)
    RAW.mindfsetxrep(state, true)
    request = RAW.mindfiteration(state)
    assert_equal :values, request.first
    while request
      kind, values = request
      if kind == :progress
        RAW.mindfrequesttermination(state)
        request = RAW.mindfiteration(state)
      else
        assert_not_empty values
        request = RAW.mindfiteration(state, values.map { |x, y| [(x - 1)**2 + y**2] })
      end
    end
    output = [nil, nil, :tail]
    point, report = RAW.mindfresultsbuf(state, output)
    assert_same output, point
    assert_equal :tail, point.last
    assert_equal 8, report.terminationtype
  end
end
