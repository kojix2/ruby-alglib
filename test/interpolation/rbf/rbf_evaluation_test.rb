# frozen_string_literal: true

require_relative '../../test_helper'

class RBFEvaluationTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_scalar_evaluators_and_derivatives_in_one_two_and_three_dimensions
    (1..3).each do |dimensions|
      coefficients = [2.0, -3.0, 4.0].take(dimensions)
      points = [0.0, 0.5, 1.0].repeated_permutation(dimensions).map do |coordinates|
        coordinates + [1.0 + coordinates.zip(coefficients).sum { |x, a| x * a }]
      end
      model = fitted_model(dimensions, 1, points)
      location = [0.2, 0.4, 0.6].take(dimensions)
      expected = 1.0 + location.zip(coefficients).sum { |x, a| x * a }
      assert_in_delta expected, RAW.public_send("rbfcalc#{dimensions}", model, *location), 1e-7
      assert_vector [expected, *coefficients], RAW.public_send("rbfdiff#{dimensions}", model, *location)
    end
  end

  def test_vector_jacobian_and_hessian_agree_with_finite_differences
    model, = fitted_vector_model
    location = [0.37, 0.59]
    values, gradient, hessian = RAW.rbfhess(model, location)
    assert_vector model.call(location), values
    assert_vector values, RAW.rbffastcalc(model, location)
    diff_value, diff_gradient = RAW.rbfdiff(model, location)
    assert_vector values, diff_value
    assert_vector gradient, diff_gradient
    assert_equal 4, gradient.size
    assert_equal 8, hessian.size

    step = 1e-5
    2.times do |axis|
      a = location.dup
      b = location.dup
      a[axis] -= step
      b[axis] += step
      low, low_diff = RAW.rbfdiff(model, a)
      high, high_diff = RAW.rbfdiff(model, b)
      2.times do |component|
        assert_in_delta (high[component] - low[component]) / (2 * step), gradient[component * 2 + axis], 1e-6
        2.times do |derivative|
          index = component * 2 + derivative
          assert_in_delta (high_diff[index] - low_diff[index]) / (2 * step), hessian[index * 2 + axis], 1e-5
        end
      end
    end
  end

  def test_buffered_methods_reuse_arrays_and_reject_stale_calculation_buffers
    model, points = fitted_vector_model
    point = [0.37, 0.59]
    values, gradient, hessian = RAW.rbfhess(model, point)
    buffers = [[nil, nil, :values_tail], [], Array.new(9, :hessian_tail)]
    native = RAW.rbfcreatecalcbuffer(model)
    assert_kind_of RAW::RBFCalcBuffer, native
    assert_same buffers[0], RAW.rbfcalcbuf(model, point, buffers[0])
    assert_same buffers[0], RAW.rbftscalcbuf(model, native, point, buffers[0])

    [[:rbfdiffbuf, []], [:rbftsdiffbuf, [native]]].each do |method, arguments|
      actual = RAW.public_send(method, model, *arguments, point, *buffers.take(2))
      actual.zip(buffers).each { |result, buffer| assert_same buffer, result }
      assert_vector gradient, actual[1]
    end
    [[:rbfhessbuf, []], [:rbftshessbuf, [native]]].each do |method, arguments|
      actual = RAW.public_send(method, model, *arguments, point, *buffers)
      actual.zip(buffers).each { |result, buffer| assert_same buffer, result }
      assert_vector hessian, actual[2].take(hessian.size)
      assert_equal :hessian_tail, actual[2].last
    end
    assert_vector values, buffers.first.take(values.size)
    assert_equal :values_tail, buffers.first.last

    untouched = [:untouched]
    assert_raise(FrozenError) { RAW.rbfhessbuf(model, point, untouched, [], [].freeze) }
    assert_raise(ArgumentError) { RAW.rbfdiffbuf(model, point, untouched, untouched) }
    assert_equal [:untouched], untouched

    RAW.rbfsetpoints(model, points)
    assert_equal 1, RAW.rbfbuildmodel(model).terminationtype
    assert_raise(ArgumentError) { RAW.rbftscalcbuf(model, native, point, buffers.first) }
    assert_raise(ArgumentError) { RAW.rbfdiff2(model, *point) }
  end

  def test_buffer_ownership_is_checked_after_ruby_number_conversion
    model, = fitted_vector_model
    buffer = RAW.rbfcreatecalcbuffer(model)
    coordinate = Class.new(Numeric) do
      define_method(:to_f) do
        RAW.rbfbuildmodel(model)
        0.37
      end
    end.new

    output = [:untouched]
    assert_raise(ArgumentError) { RAW.rbftscalcbuf(model, buffer, [coordinate, 0.59], output) }
    assert_equal [:untouched], output
  end

  private

  def fitted_vector_model
    points = Array.new(7) do |i|
      Array.new(8) do |j|
        x = i / 6.0
        y = j / 7.0
        [x, y, Math.sin(x) + x * y, x * Math.cos(y)]
      end
    end.flatten(1)
    [fitted_model(2, 2, points), points]
  end

  def fitted_model(nx, ny, points)
    model = RAW.rbfcreate(nx, ny)
    RAW.rbfsetalgothinplatespline(model)
    RAW.rbfsetpoints(model, points)
    assert_equal 1, RAW.rbfbuildmodel(model).terminationtype
    model
  end

  def assert_vector(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |value, result| assert_in_delta value, result, 1e-6 }
  end
end
