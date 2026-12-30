# frozen_string_literal: true

require 'alglib'

# Find the starting sample of a known pulse in a longer signal.
pulse = [1, 2, 1]
signal = [0, 0, 1, 2, 1, 0]
correlation = Alglib.correlate(signal, pulse)
# Nonnegative lags come first. Restrict the search to complete overlaps.
lag = (0..signal.size - pulse.size).max_by { |i| correlation[i] }
raise 'Pulse was not located' unless signal[lag, pulse.size] == pulse

puts "Pulse starts at sample #{lag}"
