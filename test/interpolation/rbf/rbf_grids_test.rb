# frozen_string_literal: true

require_relative '../../test_helper'

class RBFGridsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_scalar_grid_has_one_row_for_each_first_axis_coordinate
    model = create(2, 1) { |x, y| [2 * x - 3 * y] }
    x = [0.0, 0.3, 0.8]
    y = [0.2, 0.7]
    expected = x.map { |xx| y.map { |yy| 2 * xx - 3 * yy } }
    actual = RAW.rbfgridcalc2(model, x + [nil], y, x.size)
    assert_equal [2, 2, 2], actual.map(&:size)
    assert_vector expected.flatten, actual.flatten
  end

  def test_planar_vector_grid_and_subset_use_x_fastest
    model = create(2, 2) { |x, y| [2 * x - 3 * y, x + y] }
    x = [0.0, 0.3, 0.8]
    y = [0.2, 0.7]
    points = y.product(x)
    expected = points.flat_map { |yy, xx| [2 * xx - 3 * yy, xx + yy] }
    assert_vector expected, RAW.rbfgridcalc2v(model, x, y)
    active = [false, true, true, false, true, false]
    subset = RAW.rbfgridcalc2vsubset(model, x, y, active)
    assert_equal expected.size, subset.size
    assert_vector select_nodes(expected, active), select_nodes(subset, active)
    assert_raise(ArgumentError) { RAW.rbfgridcalc2(model, x, y) }
    assert_raise(ArgumentError) { RAW.rbfgridcalc2vsubset(model, x, y, [true]) }
  end

  def test_spatial_grid_and_subset_use_the_same_component_layout
    model = create(3, 2) { |x, y, z| [2 * x - 3 * y + z, x + y - z] }
    x = [0.0, 0.3, 0.8]
    y = [0.2, 0.7]
    z = [0.4, 0.9]
    expected = z.product(y, x).flat_map { |zz, yy, xx| [2 * xx - 3 * yy + zz, xx + yy - zz] }
    assert_vector expected, RAW.rbfgridcalc3v(model, x, y, z + [nil], nil, nil, z.size)
    active = Array.new(12) { |i| (i % 3).zero? }
    subset = RAW.rbfgridcalc3vsubset(model, x, y, z, active)
    assert_equal expected.size, subset.size
    assert_vector select_nodes(expected, active), select_nodes(subset, active)
    assert_raise(ArgumentError) { RAW.rbfgridcalc2v(model, x, y) }
  end

  private

  def create(nx, ny)
    points = [0.0, 0.5, 1.0].repeated_permutation(nx).map { |coordinates| coordinates + yield(*coordinates) }
    model = RAW.rbfcreate(nx, ny)
    RAW.rbfsetpoints(model, points)
    assert_equal 1, RAW.rbfbuildmodel(model).terminationtype
    model
  end

  def select_nodes(values, active)
    values.each_slice(2).zip(active).filter_map { |components, selected| components if selected }.flatten
  end

  def assert_vector(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |value, result| assert_in_delta value, result, 1e-6 }
  end
end
