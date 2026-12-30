# frozen_string_literal: true

require_relative '../test_helper'

class ConvolutionAndCorrelationTest < Test::Unit::TestCase
  def test_ruby_deconvolution
    [[1, 2, 3], [1i, 2, 3]].product([true, false]).each do |signal, circular|
      convolved = Alglib.convolve(signal, [2, 1], circular: circular)
      recovered = Alglib.deconvolve(convolved, [2, 1], circular: circular)
      assert_equal signal.size, recovered.size
      signal.zip(recovered).each { |a, b| assert_in_delta 0, (a - b).abs, DELTA }
    end
  end

  def test_binary_transforms_raise_on_overflow
    assert_raise(FloatDomainError) { Alglib.convolve([Float::MAX], [2]) }
    assert_raise(FloatDomainError) { Alglib.correlate([Float::MAX], [2]) }
  end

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

  def test_explicit_lengths_and_invalid_lengths
    assert_vector [3, 6], RAW.convr1d([1, 2, :unused], [3, :unused], 2, 1)
    assert_raise(ArgumentError) { RAW.convr1d([], [1]) }
    assert_raise(ArgumentError) { RAW.convr1dinv([1], [1, 2]) }
    assert_raise(ArgumentError) { RAW.corrc1d([1, 2], [3], 3) }
  end

  def test_ruby_convolution_and_correlation_dispatch_by_type_and_shape
    signal = [1, 2, 3].freeze
    other = [1, -1].freeze
    assert_vector [1, 1, 1, -3], Alglib.convolve(signal, other)
    assert_vector convolution(signal, other, circular: true), Alglib.convolve(signal, other, circular: true)
    assert_vector correlation(signal, other, circular: false), Alglib.correlate(signal, other)

    complex = [Complex(1, 1), 2]
    assert_vector correlation(complex, other, circular: true), Alglib.correlate(complex, other, circular: true)
    assert_vector convolution(complex, other, circular: false), Alglib.convolve(complex, other)
    assert_raise(ArgumentError) { Alglib.convolve(signal, [1, :tail]) }
  end

  private

  def check_convolutions(kind, signal, response, buffer_class)
    buffer = buffer_class.new
    linear = "conv#{kind}1d"
    circular = "#{linear}circular"
    # Reverse the response and cancel its conjugation to match the ordinary convolution convention.
    reference = RReference.evaluate('convolve(signal, rev(Conj(response)), type = "open")',
                                    signal: signal, response: response)

    [linear, circular].each do |method|
      expected = convolution(signal, response, circular: method == circular)
      convolved = RAW.public_send(method, signal, response)
      assert_vector expected, convolved
      assert_vector reference, convolved if method == linear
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
    # R starts with the negative lags. ALGLIB puts them after the nonnegative lags.
    reference = RReference.evaluate('convolve(signal, pattern, type = "open")',
                                    signal: signal, pattern: pattern).rotate(pattern.size - 1)
    [base, "#{base}circular"].each do |method|
      expected = correlation(signal, pattern, circular: method != base)
      correlated = RAW.public_send(method, signal, pattern)
      assert_vector expected, correlated
      assert_vector reference, correlated if method == base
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
