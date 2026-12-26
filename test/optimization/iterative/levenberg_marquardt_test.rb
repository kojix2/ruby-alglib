# frozen_string_literal: true

require_relative '../../test_helper'

class LevenbergMarquardtTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_analytic_constrained_least_squares_and_guard
    state = RAW.minlmcreatevj(2, [0, 0, nil], 2)
    assert_kind_of RAW::MinLMState, state
    RAW.minlmsetcond(state, 1e-8, 100)
    RAW.minlmsetstpmax(state, 0.0)
    RAW.minlmsetscale(state, [1, 1])
    RAW.minlmsetbc(state, [-5, -5], [5, 5])
    RAW.minlmsetlc(state, [[1, 0, 1]], [-1])
    RAW.minlmsetacctype(state, 0)
    RAW.minlmsetnonmonotonicsteps(state, 2)
    RAW.minlmoptguardgradient(state, 1e-4)
    RAW.minlmoptimize(state, method(:residuals), ->(x) { [residuals(x), [[1, 0], [0, 1]]] })
    point, report = RAW.minlmresults(state)
    assert_kind_of RAW::MinLMReport, report
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 1, point[0], 1e-6
    assert_in_delta(-1, point[1], 1e-6)
    assert_in_delta 1, report.f, 1e-6
    assert_operator report.nfunc, :>, 0
    assert_operator report.njac, :>, 0
    assert_operator report.ncholesky, :>=, 0
    assert_false RAW.minlmoptguardresults(state).badgradsuspected
  end

  def test_batched_finite_difference_replies_and_restart
    [2, 3].each do |formula|
      state = RAW.minlmcreatev(2, [0, 0], 1e-5)
      RAW.minlmsetnumdiff(state, formula)
      RAW.minlmsetcond(state, 1e-8, 100)
      request = RAW.minlmiteration(state)
      assert_equal :values, request.first
      assert_raise(ArgumentError) { RAW.minlmiteration(state, []) }
      while request
        kind, points = request
        assert_equal :values, kind
        request = RAW.minlmiteration(state, points.map { |point| residuals(point) })
      end
      out = [nil, nil, :tail]
      point, report = RAW.minlmresultsbuf(state, out)
      assert_same out, point
      assert_equal :tail, point.last
      assert_operator report.terminationtype, :>, 0
      assert_in_delta 2, point[0], 1e-6
      assert_in_delta(-1, point[1], 1e-6)

      RAW.minlmrestartfrom(state, [0, 0])
      RAW.minlmsetxrep(state, true)
      RAW.minlmoptimize(state, method(:residuals), nil, ->(_p, _f) { RAW.minlmrequesttermination(state) })
      assert_equal 8, RAW.minlmresults(state).last.terminationtype
    end
  end

  private

  def residuals(point)
    [point[0] - 2, point[1] + 1]
  end
end
