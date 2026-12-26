# frozen_string_literal: true

require_relative '../test_helper'

class SingularSpectrumAnalysisTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_direct_decomposition_and_forecasts
    model = RAW.ssacreate
    assert_kind_of RAW::SSAModel, model
    RAW.ssasetwindow(model, 4)
    RAW.ssasetmemorylimit(model, 64)
    RAW.ssasetalgotopkdirect(model, 1)
    RAW.ssaaddsequence(model, Array.new(16, 2.0) + [nil], 16)

    basis, singular_values, width, components = RAW.ssagetbasis(model)
    assert_equal [4, 1], [width, components]
    assert_operator singular_values.first, :>, 0
    basis.each { |row| assert_in_delta 0.5, row.first.abs, 1e-9 }
    recurrence, width = RAW.ssagetlrr(model)
    assert_equal 4, width
    assert_equal 3, recurrence.length
    assert_in_delta 1.0, recurrence.sum, 1e-9

    trend, noise, n = RAW.ssaanalyzelastwindow(model)
    assert_equal 4, n
    assert_constant 2.0, 4, trend
    assert_constant 0.0, 4, noise
    trend, noise = RAW.ssaanalyzelast(model, 7)
    assert_constant 2.0, 7, trend
    assert_constant 0.0, 7, noise

    input = [3, 3, 3, 3, 3, nil]
    trend, noise = RAW.ssaanalyzesequence(model, input, 5)
    assert_constant 3.0, 5, trend
    assert_constant 0.0, 5, noise
    assert_constant 2.0, 3, RAW.ssaforecastlast(model, 3)
    assert_constant 2.0, 3, RAW.ssaforecastavglast(model, 3, 4)
    assert_constant 3.0, 3, RAW.ssaforecastsequence(model, input, 3, false, 5)
    assert_constant 3.0, 3, RAW.ssaforecastavgsequence(model, input, 3, 2, true, 5)

    RAW.ssacleardata(model)
    assert_equal [0.0, 0.0], RAW.ssaforecastlast(model, 2)
    assert_equal [[[0.0], [0.0], [0.0], [0.0]], [0.0], 4, 1], RAW.ssagetbasis(model)
  end

  def test_precomputed_and_realtime_updates
    model = RAW.ssacreate
    RAW.ssasetalgoprecomputed(model, [[0.5, nil], [0.5, nil], [0.5, nil], [0.5, nil], nil], 4, 1)
    RAW.ssaaddsequence(model, [4, 4, 4, 4, 4, 4])
    assert_constant 4.0, 3, RAW.ssaforecastlast(model, 3)
    assert_equal [0.0], RAW.ssagetbasis(model)[1]
    RAW.ssaappendpointandupdate(model, 4, 1.0)
    RAW.ssaappendsequenceandupdate(model, Array.new(10, 7.0) + [nil], 1.0, 10)
    assert_constant 7.0, 3, RAW.ssaforecastlast(model, 3)

    RAW.ssacleardata(model)
    RAW.ssasetseed(model, 12)
    RAW.ssasetpoweruplength(model, 3)
    RAW.ssasetalgotopkrealtime(model, 1)
    RAW.ssaaddsequence(model, Array.new(24, 5.0))
    RAW.ssaappendpointandupdate(model, 5.0, 5.0)
    RAW.ssaappendsequenceandupdate(model, Array.new(12, 5.0), 5.0)
    assert_constant 5.0, 3, RAW.ssaforecastlast(model, 3)
    assert_raise(ArgumentError) { RAW.ssaappendsequenceandupdate(model, [5], Float::NAN) }
  end

  private

  def assert_constant(expected, length, actual)
    assert_equal length, actual.length
    actual.each { |value| assert_in_delta expected, value, 1e-5 }
  end
end
