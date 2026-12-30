# frozen_string_literal: true

require 'alglib'

samples_per_second = 64
samples = Array.new(64) { |i| Math.sin(2 * Math::PI * 7 * i / samples_per_second) }
spectrum = Alglib.fft(samples)

# Real signals have mirrored spectral peaks. Search positive frequencies.
bin = (1..samples.size / 2).max_by { |i| spectrum[i].abs }
frequency = bin * samples_per_second.to_f / samples.size
raise 'Unexpected frequency' unless frequency == 7

puts "Dominant frequency #{frequency} Hz"
