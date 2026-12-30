# frozen_string_literal: true

require 'alglib'

# The temperature approaches 20 degrees, with the difference halving every hour.
ambient = 20.0
times = [0, 1, 2, 3]
solution, report = Alglib.solve_ode([100], times) do |state, _time|
  [-Math.log(2) * (state.first - ambient)]
end
raise "Integration failed with code #{report.terminationtype}" unless solution

solution.points.zip(solution.values).each do |hour, (temperature)|
  expected = ambient + 80.0 * 0.5**hour
  raise 'Unexpected temperature' unless (temperature - expected).abs < 1e-4

  puts "After #{hour} hours, #{temperature.round(2)} degrees"
end
