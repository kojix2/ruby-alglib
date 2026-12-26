# frozen_string_literal: true

require_relative '../test_helper'

class FastTransformsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_real_and_complex_convolutions_and_their_inverses
    check_convolutions('r', [1, -2, 4, 0.5], [2, 0.25], RAW::RealTransformBuffer)
    check_convolutions('c', [Complex(1, -1), Complex(-2, 3), 4, 0.5],
                       [Complex(2, 1), Complex(0.5, -0.25)], RAW::ComplexTransformBuffer)
  end

  def test_real_and_complex_correlations_follow_alglib_lag_order
    check_correlations('r', [2, 1, -3, 5], [3, -2, 1], RAW::RealTransformBuffer)
    check_correlations('c', [Complex(1, 3), 5, -2, Complex(1, 4)],
                       [Complex(1, -1), Complex(-4, 2), 0.5], RAW::ComplexTransformBuffer)
  end

  def test_circular_transforms_fold_a_longer_pattern_or_response
    signal = [1, 2, 4]
    response = [2, 0, 1, 0.25, -0.5]
    expected = convolution(signal, response, circular: true)
    assert_vector expected, RAW.convr1dcircular(signal, response)
    assert_vector signal, RAW.convr1dcircularinv(expected, response)
    assert_vector correlation(signal, response, circular: true), RAW.corrr1dcircular(signal, response)
  end

  def test_fft_buffers_preserve_storage_but_expose_only_the_current_result
    frequencies = RAW::ComplexTransformBuffer.new
    signal = RAW::RealTransformBuffer.new
    assert_equal [], frequencies.to_a
    RAW.fftr1dbuf([1, 2, 3, 4, 5], frequencies)
    fft_capacity = frequencies.capacity
    RAW.fftr1dinvbuf(frequencies.to_a, signal)
    inverse_capacity = signal.capacity
    assert_vector [1, 2, 3, 4, 5], signal.to_a

    RAW.fftr1dbuf([1, 3, :unused], frequencies, 2)
    assert_equal 2, frequencies.length
    assert_equal fft_capacity, frequencies.capacity
    assert_vector [4, -2], frequencies.to_a
    RAW.fftr1dinvbuf(frequencies.to_a, signal, 2)
    assert_equal inverse_capacity, signal.capacity
    assert_equal 2, signal.length
    assert_vector [1, 3], signal.to_a
  end

  def test_hartley_matches_the_direct_transform_and_preserves_the_tail
    original = [1, -2, 3, 4, 5]
    values = original + [:unused]
    expected = original.each_index.map do |k|
      original.each_with_index.sum do |value, j|
        angle = 2 * Math::PI * k * j / original.size
        value * (Math.cos(angle) + Math.sin(angle))
      end
    end
    assert_same values, RAW.fhtr1d(values, original.size)
    assert_vector expected, values.take(original.size)
    assert_same values, RAW.fhtr1dinv(values, original.size)
    assert_vector original, values.take(original.size)
    assert_equal :unused, values.last
    assert_raise(FrozenError) { RAW.fhtr1d([1].freeze) }
  end

  def test_explicit_lengths_and_invalid_lengths
    assert_vector [3, 6], RAW.convr1d([1, 2, :unused], [3, :unused], 2, 1)
    assert_raise(ArgumentError) { RAW.convr1d([], [1]) }
    assert_raise(ArgumentError) { RAW.convr1dinv([1], [1, 2]) }
    assert_raise(ArgumentError) { RAW.corrc1d([1, 2], [3], 3) }
  end

  private

  def check_convolutions(kind, signal, response, buffer_class)
    buffer = buffer_class.new
    linear = "conv#{kind}1d"
    circular = "#{linear}circular"

    [linear, circular].each do |method|
      expected = convolution(signal, response, circular: method == circular)
      convolved = RAW.public_send(method, signal, response)
      assert_vector expected, convolved
      RAW.public_send("#{method}buf", signal, response, buffer)
      assert_vector expected, buffer.to_a
      previous_capacity = buffer.capacity

      assert_vector signal, RAW.public_send("#{method}inv", convolved, response)
      RAW.public_send("#{method}invbuf", convolved, response, buffer)
      assert_vector signal, buffer.to_a
      assert_equal signal.size, buffer.length
      assert_equal previous_capacity, buffer.capacity
    end
  end

  def check_correlations(kind, signal, pattern, buffer_class)
    buffer = buffer_class.new
    base = "corr#{kind}1d"
    [base, "#{base}circular"].each do |method|
      expected = correlation(signal, pattern, circular: method != base)
      assert_vector expected, RAW.public_send(method, signal, pattern)
      RAW.public_send("#{method}buf", signal, pattern, buffer)
      assert_vector expected, buffer.to_a
      assert_equal expected.size, buffer.length
    end
  end

  def convolution(left, right, circular:)
    size = circular ? left.size : left.size + right.size - 1
    result = Array.new(size, 0)
    left.each_with_index do |a, i|
      right.each_with_index { |b, j| result[(i + j) % size] += a * b }
    end
    result
  end

  def correlation(signal, pattern, circular:)
    lags = (0...signal.size).to_a
    lags.concat((1 - pattern.size...0).to_a) unless circular
    lags.map do |lag|
      pattern.each_with_index.sum do |value, index|
        position = lag + index
        position %= signal.size if circular
        (0...signal.size).cover?(position) ? value.conj * signal[position] : 0
      end
    end
  end

  def assert_vector(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each do |left, right|
      assert_in_delta left.real, right.real, 1e-10
      assert_in_delta left.imag, right.imag, 1e-10
    end
  end
end
