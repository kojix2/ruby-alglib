# frozen_string_literal: true

require_relative '../test_helper'

class DecisionSplitsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_binary_split_returns_class_probabilities_and_cross_entropy
    values = [5, 1, 4, 3, 2, 6, nil]
    labels = [1, 0, 1, 0, 0, 1]
    code, threshold, pal, pbl, par, pbr, entropy = RAW.dsoptimalsplit2(values, labels, 6)
    assert_equal 1, code
    assert_in_delta 3.5, threshold, 1e-12
    assert_equal [1.0, 0.0, 0.0, 1.0], [pal, pbl, par, pbr]
    assert_in_delta(-6 * Math.log(0.75), entropy, 1e-12)
    assert_equal(-3, RAW.dsoptimalsplit2([1, 1], [0, 1]).first)
    assert_equal(-2, RAW.dsoptimalsplit2([1, 2], [0, 2]).first)
    assert_equal(-1, RAW.dsoptimalsplit2([], []).first)
  end

  def test_fast_split_returns_sorted_observations_and_the_leave_one_out_error
    values = [5, 1, 4, 3, 2, 6]
    labels = [1, 0, 1, 0, 0, 1]
    code, threshold, rms, cv_rms, sorted_values, sorted_labels = RAW.dsoptimalsplit2fast(values, labels, 2)
    assert_equal 1, code
    assert_in_delta 3.5, threshold, 1e-12
    assert_in_delta 0.0, rms, 1e-12
    assert_in_delta 0.0, cv_rms, 1e-12
    assert_equal [1.0, 2.0, 3.0, 4.0, 5.0, 6.0], sorted_values
    assert_equal [0, 0, 0, 1, 1, 1], sorted_labels
    assert_equal [5, 1, 4, 3, 2, 6], values
    assert_equal [1, 0, 1, 0, 0, 1], labels
    assert_equal(-2, RAW.dsoptimalsplit2fast([1, 2], [0, 2], 2).first)
    assert_raise(ArgumentError) { RAW.dsoptimalsplit2fast(values, labels, 2, Float::NAN) }
  end
end
