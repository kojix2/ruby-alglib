# frozen_string_literal: true

require_relative '../../test_helper'

class Spline3DTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  X = [2.0, 0.0, 1.0].freeze
  Y = [3.0, 1.0].freeze
  Z = [4.0, 2.0].freeze
  FIRST = ->(x, y, z) { 1 + 2 * x - 3 * y + 4 * z + 5 * x * y - 2 * x * z + 3 * y * z + 0.5 * x * y * z }
  SECOND = ->(x, y, z) { 7 - x + 2 * y - z }

  def test_scalar_and_vector_interpolants_reorder_all_three_axes
    scalar = RAW.spline3dbuildtrilinearv(X, Y, Z, values(FIRST))
    vector = RAW.spline3dbuildtrilinearv(X, Y, Z, values(FIRST, SECOND), 2)
    assert_kind_of RAW::Spline3DInterpolant, scalar

    point = [0.25, 2.25, 3.0]
    expected = [FIRST.call(*point), SECOND.call(*point)]
    assert_in_delta expected.first, RAW.spline3dcalc(scalar, *point), 1e-12
    assert_in_delta expected.first, scalar.call(*point), 1e-12
    assert_vector expected, RAW.spline3dcalcv(vector, *point)
    assert_vector expected, vector.call(*point)
    assert_raise(ArgumentError) { RAW.spline3dcalc(vector, *point) }
  end

  def test_buffered_rebuild_and_evaluation_reuse_ruby_objects
    spline = RAW::Spline3DInterpolant.new
    assert_raise(RuntimeError) { spline.call(1, 2, 3) }
    RAW.spline3dbuildtrilinearvbuf(X + [nil], Y + [nil], Z + [nil], values(FIRST, SECOND), 2, spline, 3, 2, 2)

    buffer = [nil, nil, :tail]
    result = RAW.spline3dcalcvbuf(spline, 0.5, 2, 3, buffer)
    assert_same buffer, result
    assert_vector [FIRST.call(0.5, 2, 3), SECOND.call(0.5, 2, 3)], result.take(2)
    assert_equal :tail, result.last

    assert_raise(ArgumentError) { RAW.spline3dbuildtrilinearvbuf(X, [1, 1], Z, values(FIRST), 1, spline) }
    assert_equal result.take(2), spline.call(0.5, 2, 3)
    RAW.spline3dbuildtrilinearvbuf(X, Y, Z, values(SECOND), 1, spline)
    assert_in_delta SECOND.call(0.5, 2, 3), spline.call(0.5, 2, 3), 1e-12
  end

  def test_unpack_returns_the_cell_polynomials_for_each_component
    spline = RAW.spline3dbuildtrilinearv(X, Y, Z, values(FIRST, SECOND), 2)
    nx, ny, nz, components, type, cells = RAW.spline3dunpackv(spline)
    assert_equal [3, 2, 2, 2, 1], [nx, ny, nz, components, type]
    assert_equal 4, cells.size
    assert_equal [0.0, 1.0, 1.0, 3.0, 2.0, 4.0], cells.first.take(6)

    x, y, z = [0.25, 1.5, 2.75]
    local_x = x - cells[0][0]
    local_y = y - cells[0][2]
    local_z = z - cells[0][4]
    terms = [1, local_x, local_y, local_x * local_y, local_z,
             local_x * local_z, local_y * local_z, local_x * local_y * local_z]
    assert_in_delta FIRST.call(x, y, z), terms.zip(cells[0].drop(6)).sum { |term, c| term * c }, 1e-12
    assert_in_delta SECOND.call(x, y, z), terms.zip(cells[1].drop(6)).sum { |term, c| term * c }, 1e-12
  end

  def test_transformations_handle_reversed_and_constant_axes
    spline = RAW.spline3dbuildtrilinearv(X, Y, Z, values(FIRST, SECOND), 2)
    RAW.spline3dlintransxyz(spline, -1, 2, 0, 2.5, 2, 1)
    point = [1.25, 7.0, 0.75]
    values_at_point = [FIRST.call(0.75, 2.5, 2.5), SECOND.call(0.75, 2.5, 2.5)]
    assert_vector values_at_point, spline.call(*point)

    RAW.spline3dlintransf(spline, 2, -3)
    assert_vector values_at_point.map { |value| 2 * value - 3 }, spline.call(*point)
  end

  def test_resampling_keeps_x_fastest_in_the_flattened_output
    field = ->(x, y, z) { 2 * x + 3 * y + 5 * z }
    old = (0..1).flat_map { |z| (0..2).flat_map { |y| (0..1).map { |x| field.call(x, y, z) } } }
    result = RAW.spline3dresampletrilinear(old + [nil], 2, 3, 2, 3, 2, 5)
    expected = (0..2).flat_map do |k|
      (0..1).flat_map do |j|
        (0..4).map { |i| field.call(i / 4.0, j * 2.0, k / 2.0) }
      end
    end
    assert_vector expected, result
    assert_raise(ArgumentError) { RAW.spline3dresampletrilinear([1], 2, 3, 2, 3, 2, 5) }
    assert_raise(ArgumentError) { RAW.spline3dresampletrilinear(old, 2, 3, 2, 1, 2, 5) }
  end

  private

  def values(*models)
    Z.flat_map { |z| Y.flat_map { |y| X.flat_map { |x| models.map { |f| f.call(x, y, z) } } } }
  end

  def assert_vector(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |value, result| assert_in_delta value, result, 1e-11 }
  end
end
