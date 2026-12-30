# frozen_string_literal: true

require 'alglib'

# Each feature row contains one time. The model block returns one predicted value.
times = [[0], [1], [2], [3]]
observed = [2, 1, 0.5, 0.25]
parameters, report = Alglib.fit_nonlinear_least_squares(times, observed, initial: [1.5, 0.5]) do |(a, rate), (t)|
  a * Math.exp(-rate * t)
end
raise "Fit stopped with code #{report.terminationtype}" unless parameters

amplitude, rate = parameters
half_life = Math.log(2) / rate
raise 'Unexpected decay curve' unless (amplitude - 2).abs < 1e-5 && (half_life - 1).abs < 1e-5

puts "Amplitude #{amplitude.round(4)}, half-life #{half_life.round(4)}"
