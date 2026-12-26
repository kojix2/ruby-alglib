# frozen_string_literal: true

module Alglib
  # Forward discrete Fourier transform. The result contains all frequencies.
  def self.fft(values)
    return Raw.fftc1d(values.dup) if values.any?(Complex)

    Raw.fftr1d(values)
  end

  # Inverse discrete Fourier transform of the full complex spectrum.
  def self.ifft(spectrum)
    Raw.fftc1dinv(spectrum.dup)
  end
end
