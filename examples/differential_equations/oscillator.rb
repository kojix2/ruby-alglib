# frozen_string_literal: true

require 'alglib'

# Use position and velocity as the two components of the state.
times = (0..4).map { |i| i * Math::PI / 2 }
solution, report = Alglib.solve_ode([1, 0], times, tolerance: 1e-10) do |(position, velocity), _time|
  [velocity, -position]
end
raise "Integration failed with code #{report.terminationtype}" unless solution

solution.points.zip(solution.values).each do |time, (x, v)|
  raise 'Unexpected position' unless (x - Math.cos(time)).abs < 1e-6
  raise 'Unexpected velocity' unless (v + Math.sin(time)).abs < 1e-6

  puts "t = #{time.round(3)}, position = #{x.round(4)}, velocity = #{v.round(4)}"
end
