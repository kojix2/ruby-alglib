# frozen_string_literal: true

require_relative '../../test_helper'

class Spline2DBoundariesTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  X = [2.0, 0.0, 1.0].freeze
  Y = [3.0, 1.0, 2.0].freeze
  FIELD = ->(x, y) { x**3 + y**3 + x * y }
  DX = ->(x, y) { 3 * x**2 + y }
  DY = ->(x, y) { 3 * y**2 + x }
  DXY = ->(_x, _y) { 1 }

  def test_hermite_builder_uses_values_and_derivatives_for_each_component
    second = ->(x, y) { x * y }
    second_dx = ->(_x, y) { y }
    second_dy = ->(x, _y) { x }
    model = RAW.spline2dbuildhermitev(X, Y, flat_grid(FIELD, second), flat_grid(DX, second_dx),
                                    flat_grid(DY, second_dy), flat_grid(DXY, DXY), 2)
    x, y = [0.25, 2.8]
    expected = [FIELD.call(x, y), second.call(x, y)]
    actual = model.call(x, y)
    assert_equal 2, actual.length
    expected.zip(actual).each { |value, result| assert_in_delta value, result, 1e-10 }
    assert_in_delta DX.call(x, y), RAW.spline2ddiffvi(model, x, y, 0)[1], 1e-10
  end

  def test_clamped_boundaries_use_the_normal_derivatives
    data = flat_grid(FIELD)
    bottom = [1, X.map { |x| DY.call(x, Y.min) }]
    top = [1, X.map { |x| DY.call(x, Y.max) }]
    left = [1, Y.map { |y| DX.call(X.min, y) }]
    right = [1, Y.map { |y| DX.call(X.max, y) }]
    model = RAW.spline2dbuildclampedv(X, Y, data, bottom, top, left, right, [1, 1, 1, 1])
    assert_in_delta FIELD.call(0.25, 2.8), model.call(0.25, 2.8), 1e-10

    mixed = RAW.spline2dbuildclampedv(X, Y, data, bottom, nil, left, nil, [1, nil, nil, nil])
    assert_in_delta DY.call(0.4, 1.0), RAW.spline2ddiff(mixed, 0.4, 1.0)[2], 1e-10
    assert_in_delta DX.call(0.0, 1.4), RAW.spline2ddiff(mixed, 0.0, 1.4)[1], 1e-10
    assert_raise(ArgumentError) { RAW.spline2dbuildclampedv(X, Y, data, bottom, nil, left) }
    assert_kind_of RAW::Spline2DInterpolant, RAW.spline2dbuildclampedv(X, Y, data)
  end

  private

  def flat_grid(*fields)
    Y.flat_map { |y| X.flat_map { |x| fields.map { |field| field.call(x, y) } } }
  end
end
