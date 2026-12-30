# frozen_string_literal: true

require_relative '../test_helper'

class FourierAndHartleyTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_real_round_trip
    values = [1, 2, 3, 4, 5]
    recovered = Alglib.inverse_real_fft(Alglib.fft(values))
    values.zip(recovered).each { |a, b| assert_in_delta a, b, DELTA }
  end

  def test_real_fft_and_inverse
    input = [1, 2, 3, 4]
    spectrum = Alglib::Raw.fftr1d(input)
    assert_complex_values [10, Complex(-2, 2), -2, Complex(-2, -2)], spectrum
    assert_equal [1, 2, 3, 4], input
    assert_complex_values input, Alglib::Raw.fftr1dinv(spectrum)
    assert_complex_values input, Alglib::Raw.fftr1dinv(spectrum.take(3), 4)
    assert_complex_values spectrum, Alglib.fft(input)
  end

  def test_forward_and_inverse_complex_fft_update_only_requested_prefix
    input = [Complex(1, 1), Complex(2, -1), :unused]
    assert_same input, Alglib::Raw.fftc1d(input, 2)
    assert_complex_values [3, Complex(-1, 2)], input.take(2)
    assert_equal :unused, input.last
    assert_same input, Alglib::Raw.fftc1dinv(input, 2)
    assert_complex_values [Complex(1, 1), Complex(2, -1)], input.take(2)
    assert_equal :unused, input.last
  end

  def test_ruby_fft_helpers_preserve_their_inputs
    input = [Complex(1, 2), Complex(-3, 4), Complex(5, -6)].freeze
    spectrum = Alglib.fft(input).freeze
    assert_complex_values input, Alglib.ifft(spectrum)
  end

  def test_real_and_complex_fft_match_r_on_odd_and_even_lengths
    real = [2.5, -1, 0.25, 3, -2, 5, 0.5]
    complex = [Complex(1, 2), -3, Complex(4, -1), 0, Complex(2, 0.5), -2]
    reference = RReference.evaluate(<<~R, real: real, complex: complex)
      list(real = fft(real), complex = fft(complex),
           inverse = fft(complex, inverse = TRUE) / length(complex))
    R

    assert_complex_values reference.fetch('real'), RAW.fftr1d(real)
    assert_complex_values reference.fetch('complex'), Alglib.fft(complex)
    assert_complex_values reference.fetch('inverse'), Alglib.ifft(complex)
    assert_complex_values real, RAW.fftr1dinv(reference.fetch('real').take(real.size / 2 + 1), real.size)
  end

  def test_lengths_and_mutation_errors
    assert_complex_values [3, -1], Alglib::Raw.fftr1d([1, 2, :unused], 2)
    assert_raise(ArgumentError) { Alglib::Raw.fftr1d([]) }
    assert_raise(ArgumentError) { Alglib::Raw.fftc1d([1], 2) }
    assert_raise(ArgumentError) { Alglib::Raw.fftr1dinv([1], 4) }
    assert_raise(FrozenError) { Alglib::Raw.fftc1d([Complex(1)].freeze) }
  end

  def test_fft_buffers_preserve_storage_but_expose_only_the_current_result
    frequencies = RAW::ComplexTransformBuffer.new
    signal = RAW::RealTransformBuffer.new
    assert_equal [], frequencies.to_a
    RAW.fftr1dbuf([1, 2, 3, 4, 5], frequencies)
    fft_capacity = frequencies.capacity
    RAW.fftr1dinvbuf(frequencies.to_a, signal)
    inverse_capacity = signal.capacity
    assert_complex_values [1, 2, 3, 4, 5], signal.to_a

    RAW.fftr1dbuf([1, 3, :unused], frequencies, 2)
    assert_equal 2, frequencies.length
    assert_equal fft_capacity, frequencies.capacity
    assert_complex_values [4, -2], frequencies.to_a
    RAW.fftr1dinvbuf(frequencies.to_a, signal, 2)
    assert_equal inverse_capacity, signal.capacity
    assert_equal 2, signal.length
    assert_complex_values [1, 3], signal.to_a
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
    assert_complex_values expected, values.take(original.size)
    assert_same values, RAW.fhtr1dinv(values, original.size)
    assert_complex_values original, values.take(original.size)
    assert_equal :unused, values.last
    assert_raise(FrozenError) { RAW.fhtr1d([1].freeze) }
  end

  def test_ruby_hartley_preserves_inputs
    input = [1, 2].freeze
    transformed = Alglib.hartley_transform(input)
    assert_complex_values [3, -1], transformed
    assert_complex_values input, Alglib.hartley_transform(transformed.freeze, inverse: true)
    assert_raise(ArgumentError) { Alglib.fft([1, :unused]) }
  end

  def test_ruby_fft_requires_values_representable_in_native_precision
    large = 10**400
    assert_raise(ArgumentError) { Alglib.fft([large]) }
    assert_raise(ArgumentError) { Alglib.fft([Complex(0, large)]) }
    assert_complex_values [3], Alglib.fft([Rational(3, 1)])
  end

  def test_nonfinite_transforms_raise_without_publishing_output
    limit = Float::MAX
    original = [Complex(limit), Complex(limit), :tail]
    values = original.dup
    assert_raise(FloatDomainError) { RAW.fftc1d(values, 2) }
    assert_equal original, values
    assert_raise(FloatDomainError) { Alglib.fft([limit, limit]) }
    assert_raise(FloatDomainError) { Alglib.hartley_transform([limit, limit]) }

    buffer = RAW::ComplexTransformBuffer.new
    RAW.fftr1dbuf([1, 1], buffer)
    assert_raise(FloatDomainError) { RAW.fftr1dbuf([limit, limit], buffer) }
    assert_empty buffer.to_a
    RAW.fftr1dbuf([1, 1], buffer)
    assert_complex_values [2, 0], buffer.to_a
  end

  private

  def assert_complex_values(expected, actual)
    assert_equal expected.length, actual.length
    expected.zip(actual).each do |left, right|
      assert_in_delta left.real, right.real, 1e-10
      assert_in_delta left.imag, right.imag, 1e-10
    end
  end
end
