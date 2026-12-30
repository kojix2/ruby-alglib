# frozen_string_literal: true

require 'numo/narray/alt'
require 'alglib'

# A real signal gives a complex spectrum. Keep the spectrum in Numo,
# then use an ordinary Ruby Array for the recovered signal.
signal = Numo::DFloat[0, 1, 0, -1, 0, 1, 0, -1]
spectrum = Alglib.fft(signal, output: :numo)
raise 'Expected complex coefficients' unless spectrum.is_a?(Numo::DComplex)

recovered = Alglib.inverse_real_fft(spectrum)
raise 'Unexpected inverse' unless recovered.is_a?(Array) && recovered.map(&:round) == signal.to_a

p spectrum.abs
