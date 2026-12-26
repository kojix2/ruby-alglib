# frozen_string_literal: true

require_relative '../../test_helper'

class Spline2DTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  X = [2.0, 0.0, 1.0].freeze
  Y = [4.0, 2.0, 1.0, 3.0].freeze
  BILINEAR = ->(x, y) { 1 + 2 * x - 3 * y + 4 * x * y }
  QUADRATIC = ->(x, y) { BILINEAR.call(x, y) + 5 * x**2 - 6 * y**2 }

  def test_scalar_and_vector_grid_builders_reorder_their_axes
    point = [0.4, 2.5]
    [[:bilinear, BILINEAR], [:bicubic, QUADRATIC]].each do |method, field|
      expected = field.call(*point)
      model = RAW.public_send("spline2dbuild#{method}", X, Y, grid(field))
      assert_kind_of RAW::Spline2DInterpolant, model
      assert_in_delta expected, model.call(*point), 1e-10
      assert_in_delta expected, RAW.spline2dcalc(model, *point), 1e-10

      model = RAW.public_send("spline2dbuild#{method}v", X, Y, flat_grid(field, field), 2)
      assert_vector [expected, expected], model.call(*point)
      assert_in_delta expected, RAW.spline2dcalcvi(model, *point, 1), 1e-10
      assert_raise(ArgumentError) { RAW.spline2dcalc(model, *point) }
      assert_raise(ArgumentError) { RAW.spline2dcalcvi(model, *point, 2) }
    end
  end

  def test_reports_first_and_second_derivatives_by_component
    x = 0.4
    y = 2.5
    value = QUADRATIC.call(x, y)
    dx = 2 + 4 * y + 10 * x
    dy = -3 + 4 * x - 12 * y
    scalar = RAW.spline2dbuildbicubicv(X, Y, flat_grid(QUADRATIC))
    vector = RAW.spline2dbuildbicubicv(X, Y, flat_grid(BILINEAR, QUADRATIC), 2)

    assert_vector [value, dx, dy], RAW.spline2ddiff(scalar, x, y)
    assert_vector [value, dx, dy], RAW.spline2ddiffvi(vector, x, y, 1)
    assert_vector [value, dx, dy, 10, 4, -12], RAW.spline2ddiff2(scalar, x, y)
    assert_vector [value, dx, dy, 10, 4, -12], RAW.spline2ddiff2vi(vector, x, y, 1)
    assert_raise(ArgumentError) { RAW.spline2ddiffvi(vector, x, y, -1) }
  end

  def test_buffered_calls_preserve_the_output_array_and_trailing_entries
    model = RAW::Spline2DInterpolant.new
    assert_raise(RuntimeError) { model.call(0, 0) }
    RAW.spline2dbuildbilinearvbuf(X, Y, flat_grid(BILINEAR, BILINEAR), 2, model)
    buffer = [:initial, :initial, :tail]
    point = [0.4, 2.5]
    expected = BILINEAR.call(*point)

    assert_same buffer, RAW.spline2dcalcvbuf(model, *point, buffer)
    assert_vector [expected, expected], buffer.take(2)
    assert_equal :tail, buffer.last
    RAW.spline2dbuildbicubicvbuf(X + [nil], Y, flat_grid(QUADRATIC), 1, model, X.size)
    assert_vector [QUADRATIC.call(*point)], RAW.spline2dcalcv(model, *point)
  end

  def test_nodes_marked_missing_produce_holes_and_ignore_their_values
    axis = [0, 1, 2, 3]
    mask = [true] + [false] * 15
    data = axis.flat_map { |y| axis.map { |x| BILINEAR.call(x, y) } }
    data[0] = nil
    %i[bilinear bicubic].each do |kind|
      model = RAW.public_send("spline2dbuild#{kind}missing", axis, axis, data, mask)
      assert_predicate model.call(0.5, 0.5), :nan?
      assert_in_delta BILINEAR.call(2.5, 2.5), model.call(2.5, 2.5), 1e-10

      buffer = RAW::Spline2DInterpolant.new
      RAW.public_send("spline2dbuild#{kind}missingbuf", axis, axis, data, mask, 1, buffer)
      serialized = RAW.spline2dserialize(buffer)
      decoded = RAW.spline2dunserialize(serialized)
      assert_predicate decoded.call(0.5, 0.5), :nan?
      assert_in_delta model.call(2.5, 2.5), decoded.call(2.5, 2.5), 1e-10
      _, _, _, cells = RAW.spline2dunpackv(decoded)
      assert_equal 0.0, cells[0][20]
      assert_equal 1.0, cells[-1][20]
    end
  end

  def test_transformation_and_copy_leave_the_original_evaluable
    original = RAW.spline2dbuildbicubicv(X, Y, flat_grid(QUADRATIC))
    model = RAW.spline2dcopy(original)
    RAW.spline2dlintransxy(model, -2, 2, 0, 2.5)
    RAW.spline2dlintransf(model, 3, 7)
    point = [0.6, 20]
    assert_in_delta 3 * QUADRATIC.call(0.8, 2.5) + 7, model.call(*point), 1e-10
    assert_in_delta QUADRATIC.call(*point), original.call(*point), 1e-6
  end

  def test_cell_tables_and_resampling_preserve_dimensions
    model = RAW.spline2dbuildbicubicv(X, Y, flat_grid(QUADRATIC))
    height, width, scalar_cells = RAW.spline2dunpack(model)
    m, n, d, vector_cells = RAW.spline2dunpackv(model)
    assert_equal [Y.size, X.size], [height, width]
    assert_equal [height, width, 1], [m, n, d]
    assert_equal (height - 1) * (width - 1), scalar_cells.length
    assert_equal scalar_cells, vector_cells.map { |cell| cell.take(20) }

    field = ->(x, y) { 2 * x - 3 * y + 1 }
    original = Array.new(3) { |j| Array.new(4) { |i| field.call(i, j) } }
    expected = Array.new(4) { |j| Array.new(5) { |i| field.call(i * 3.0 / 4, j * 2.0 / 3) } }
    %i[spline2dresamplebilinear spline2dresamplebicubic].each do |method|
      actual = RAW.public_send(method, original, 4, 5)
      assert_equal [5, 5, 5, 5], actual.map(&:size)
      assert_vector expected.flatten, actual.flatten
    end
  end

  private

  def grid(field)
    Y.map { |y| X.map { |x| field.call(x, y) } }
  end

  def flat_grid(*fields)
    Y.flat_map { |y| X.flat_map { |x| fields.map { |field| field.call(x, y) } } }
  end

  def assert_vector(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |value, result| assert_in_delta value, result, 1e-10 }
  end
end
