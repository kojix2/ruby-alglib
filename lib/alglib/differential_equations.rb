# frozen_string_literal: true

module Alglib
  ODESolution = Struct.new(:points, :values)

  # Return [solution, report] or [nil, report]. The block receives
  # (y, x) and returns dy/dx.
  def self.solve_ode(initial, points, tolerance: 1e-8, initial_step: 0.0, &derivative)
    raise ArgumentError, 'a derivative block is required' unless derivative

    Arguments.vector!(initial, 'initial state')
    Arguments.vector!(points, 'points')
    points = points.map(&:to_f)
    intervals = points.each_cons(2)
    unless intervals.all? { |left, right| left < right } || intervals.all? { |left, right| left > right }
      raise ArgumentError, 'points must be strictly ascending or descending at working precision'
    end

    Arguments.positive!(tolerance, 'tolerance')
    Arguments.nonnegative!(initial_step, 'initial_step')
    state = Raw.odesolverrkck(initial, points, tolerance, initial_step)
    Raw.odesolversolve(state, derivative)
    grid, values, report = Raw.odesolverresults(state)
    solver_result(ODESolution.new(grid, values), report)
  end
end
