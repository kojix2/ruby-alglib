# frozen_string_literal: true

require_relative '../../test_helper'

class DerivativeFreeLeastSquaresTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_both_derivative_free_algorithms
    state = RAW.nlscreatedfo(2, [0, 0, nil], 2)
    assert_kind_of RAW::NLSState, state
    RAW.nlssetbc(state, [-5, -5], [3, 5])
    RAW.nlssetscale(state, [1, 0.5])
    RAW.nlssetcond(state, 1e-7, 200)
    RAW.nlssetalgo2ps(state)
    RAW.nlsoptimize(state, method(:residuals))
    point, report = RAW.nlsresults(state)
    assert_kind_of RAW::NLSReport, report
    assert_solution(point, report)

    RAW.nlsrestartfrom(state, [0.5, 0.5])
    RAW.nlssetalgodfolsa(state)
    request = RAW.nlsiteration(state)
    while request
      kind, points = request
      assert_equal :values, kind
      request = RAW.nlsiteration(state, points.map { |point| residuals(point) })
    end
    output = [nil, nil, :tail]
    point, report = RAW.nlsresultsbuf(state, output)
    assert_same output, point
    assert_equal :tail, point.last
    assert_solution(point, report)

    RAW.nlsrestartfrom(state, [0.5, 0.5])
    RAW.nlssetxrep(state, true)
    RAW.nlsoptimize(state, method(:residuals), nil, ->(_p, _f) { RAW.nlsrequesttermination(state) })
    assert_equal 8, RAW.nlsresults(state).last.terminationtype
  end

  private

  def residuals(point)
    [point[0] - 2, point[1] + 1]
  end

  def assert_solution(point, report)
    assert_operator report.terminationtype, :>, 0
    assert_operator report.nfunc, :>, 0
    assert_in_delta 2, point[0], 1e-4
    assert_in_delta(-1, point[1], 1e-4)
  end
end
