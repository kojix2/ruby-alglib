# frozen_string_literal: true

require_relative '../test_helper'

class CurveSimplificationTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_unordered_graph_is_simplified_by_section_count_or_tolerance
    x = [4, 1, 0, 2, 3]
    y = [0, 1, 0, 2, 1]

    expected = [[0.0, 2.0, 4.0], [0.0, 2.0, 0.0], 2]
    assert_equal expected, RAW.lstfitpiecewiselinearrdpfixed(x + [nil], y, 2, 5)
    assert_equal expected, RAW.lstfitpiecewiselinearrdp(x, y, 0.1)
    assert_equal [[0.0, 4.0], [0.0, 0.0], 1], RAW.lstfitpiecewiselinearrdpfixed(x, y, 1)
    assert_equal [[], [], 0], RAW.lstfitpiecewiselinearrdp([1.0], [2.0], 0.01)
    assert_raise(ArgumentError) { RAW.lstfitpiecewiselinearrdp([0, 1], [0], 0.01) }
  end

  def test_parametric_simplification_preserves_point_order_and_indices
    points = [[0, 0], [0.5, 0], [1, 0], [1, 0.5], [1, 1]]
    expected = [[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]], [0, 2, 4], 2]
    assert_equal expected, RAW.parametricrdpfixed(points, 2)
    assert_equal expected, RAW.parametricrdpfixed(points, 0, 0.01)
    assert_equal expected, RAW.parametricrdpfixed(points.map { |p| p + [nil] } + [nil], 2, 0, 5, 2)
    assert_equal expected, RAW.parametricrdpfixed(points + [nil], 2, 0, 5)
    assert_equal [[], [], 0], RAW.parametricrdpfixed([[1, 2], [1, 2]])
    assert_equal [[], [], 0], RAW.parametricrdpfixed([])
    assert_raise(ArgumentError) { RAW.parametricrdpfixed(points, -1) }
  end
end
