# frozen_string_literal: true

require 'alglib'

# Two singular components capture a sinusoid. The window spans two periods.
cycle = [0, 1, 0, -1]
series = Alglib.ssa(cycle * 8, window: 8, components: 2, seed: 5)
forecast = series.forecast(cycle.length)
raise 'Period was lost' unless forecast.zip(cycle).all? { |a, b| (a - b).abs < 1e-6 }

p forecast.map { |x| x.round(5) }
