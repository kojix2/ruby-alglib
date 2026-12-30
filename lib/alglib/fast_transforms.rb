# frozen_string_literal: true

module Alglib
  # Forward discrete Fourier transform. The result contains all frequencies.
  #
  # @example Recover a real signal
  #   spectrum = Alglib.fft([1, 2, 3, 4])
  #   Alglib.inverse_real_fft(spectrum).map(&:round) # => [1, 2, 3, 4]
  def self.fft(values, output: :array)
    values = ArrayInput.prepare(values)
    if values.is_a?(Array)
      values = Arguments.vector!(values, 'values', complex: true)
      return ArrayInput.output(Raw.fftc1d(values), output) if Arguments.complex_values?(values)
    end
    result = Raw.fftr1d(values)
    ArrayInput.output(result, output)
  end

  # Inverse discrete Fourier transform of the full complex spectrum.
  def self.ifft(spectrum, output: :array)
    spectrum = Arguments.vector!(spectrum, 'spectrum', complex: true)
    ArrayInput.output(Raw.fftc1dinv(spectrum), output)
  end

  # Invert a real signal's Fourier transform.
  def self.inverse_real_fft(spectrum, output: :array)
    ArrayInput.output(Raw.fftr1dinv(Arguments.vector!(spectrum, 'spectrum', complex: true)), output)
  end

  # Recover a signal from its convolution with a known response. Match the original circular setting.
  def self.deconvolve(signal, response, circular: false, output: :array)
    ArrayInput.output(binary_transform('conv', signal, response, circular, inverse: true), output)
  end

  # Convolve real or complex vectors. Linear convolution returns signal.size + response.size - 1 samples.
  def self.convolve(signal, response, circular: false, output: :array)
    ArrayInput.output(binary_transform('conv', signal, response, circular), output)
  end

  # Nonnegative lags come first, followed by negative lags.
  def self.correlate(signal, pattern, circular: false, output: :array)
    ArrayInput.output(binary_transform('corr', signal, pattern, circular), output)
  end

  # Return a real discrete Hartley transform. Set inverse to recover the original samples.
  def self.hartley_transform(values, inverse: false, output: :array)
    values = Arguments.vector!(values, 'values')
    Arguments.boolean!(inverse, 'inverse')
    ArrayInput.output(inverse ? Raw.fhtr1dinv(values) : Raw.fhtr1d(values), output)
  end

  def self.binary_transform(operation, signal, other, circular, inverse: false)
    Arguments.boolean!(circular, 'circular')
    signal = Arguments.vector!(signal, 'signal', complex: true)
    other = Arguments.vector!(other, 'second input', complex: true)
    kind = Arguments.complex_values?(signal) || Arguments.complex_values?(other) ? 'c' : 'r'
    Raw.public_send("#{operation}#{kind}1d#{'circular' if circular}#{'inv' if inverse}", signal, other)
  end
  private_class_method :binary_transform
end
