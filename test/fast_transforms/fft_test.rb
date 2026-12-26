# frozen_string_literal: true

require_relative '../test_helper'

class FFTTest < Test::Unit::TestCase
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

  def test_lengths_and_mutation_errors
    assert_complex_values [3, -1], Alglib::Raw.fftr1d([1, 2, :unused], 2)
    assert_raise(ArgumentError) { Alglib::Raw.fftr1d([]) }
    assert_raise(ArgumentError) { Alglib::Raw.fftc1d([1], 2) }
    assert_raise(ArgumentError) { Alglib::Raw.fftr1dinv([1], 4) }
    assert_raise(FrozenError) { Alglib::Raw.fftc1d([Complex(1)].freeze) }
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
