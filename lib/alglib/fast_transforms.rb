# frozen_string_literal: true

module Alglib
  # Forward discrete Fourier transform. The result contains all frequencies.
  def self.fft(values)
    values = Arguments.vector!(values, 'values', complex: true)
    return Raw.fftc1d(values) if Arguments.complex_values?(values)

    Raw.fftr1d(values)
  end

  # Inverse discrete Fourier transform of the full complex spectrum.
  def self.ifft(spectrum)
    spectrum = Arguments.vector!(spectrum, 'spectrum', complex: true)
    Raw.fftc1dinv(spectrum)
  end

  def self.convolve(signal, response, circular: false)
    binary_transform('conv', signal, response, circular)
  end

  # Nonnegative lags come first, followed by negative lags.
  def self.correlate(signal, pattern, circular: false)
    binary_transform('corr', signal, pattern, circular)
  end

  def self.hartley_transform(values, inverse: false)
    values = Arguments.vector!(values, 'values')
    Arguments.boolean!(inverse, 'inverse')
    inverse ? Raw.fhtr1dinv(values) : Raw.fhtr1d(values)
  end

  def self.binary_transform(operation, signal, other, circular)
    Arguments.boolean!(circular, 'circular')
    signal = Arguments.vector!(signal, 'signal', complex: true)
    other = Arguments.vector!(other, 'second input', complex: true)
    kind = Arguments.complex_values?(signal) || Arguments.complex_values?(other) ? 'c' : 'r'
    Raw.public_send("#{operation}#{kind}1d#{'circular' if circular}", signal, other)
  end
  private_class_method :binary_transform
end
