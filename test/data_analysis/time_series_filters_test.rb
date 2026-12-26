# frozen_string_literal: true

require_relative '../test_helper'

class TimeSeriesFiltersTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_simple_and_exponential_averages_update_the_requested_prefix
    simple = [1, 2, 3, 4, :tail]
    assert_same simple, RAW.filtersma(simple, 2, 4)
    assert_equal [1.0, 1.5, 2.5, 3.5, :tail], simple

    exponential = [1, 2, 3, 4, :tail]
    assert_same exponential, RAW.filterema(exponential, 0.5, 4)
    assert_equal [1.0, 1.5, 2.25, 3.125, :tail], exponential
  end

  def test_linear_regression_average_uses_the_endpoint_of_each_window
    rolling = [0, 0, 3, 0]
    assert_same rolling, RAW.filterlrma(rolling, 3)
    [0.0, 0.0, 2.5, 1.0].zip(rolling).each { |value, result| assert_in_delta value, result, 1e-12 }

    prefix = [0, 0, 3, 0]
    RAW.filterlrma(prefix, 2**50)
    assert_in_delta 2.5, prefix[2], 1e-12
    assert_in_delta 1.2, prefix[3], 1e-12
    assert_equal [], RAW.filtersma([], 3)
  end

  def test_invalid_inputs_leave_the_array_unchanged
    array = [1, 2, 3]
    assert_raise(ArgumentError) { RAW.filtersma(array, 0) }
    assert_raise(RuntimeError) { RAW.filterema(array, 1.5) }
    assert_raise(ArgumentError) { RAW.filterlrma(array, 3, 4) }
    assert_equal [1, 2, 3], array
    assert_raise(FrozenError) { RAW.filtersma(array.freeze, 3) }
  end
end
