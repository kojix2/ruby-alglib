# frozen_string_literal: true

module Alglib
  # Return [points, solution, report] or [nil, report]. The block receives
  # (y, x) and returns dy/dx.
  def self.solve_ode(initial, points, tolerance: 1e-8, step: 0.0, &derivative)
    raise ArgumentError, 'a derivative block is required' unless derivative

    Arguments.vector!(initial, 'initial state')
    Arguments.vector!(points, 'points')
    intervals = points.each_cons(2)
    unless intervals.all? { |left, right| left < right } || intervals.all? { |left, right| left > right }
      raise ArgumentError, 'points must be strictly ascending or descending'
    end

    Arguments.positive!(tolerance, 'tolerance')
    Arguments.in_range!(step, 0..Float::INFINITY, 'step')
    state = Raw.odesolverrkck(initial, points, tolerance, step)
    Raw.odesolversolve(state, derivative)
    grid, solution, report = Raw.odesolverresults(state)
    report.terminationtype.positive? ? [grid, solution, report] : [nil, report]
  end
end
