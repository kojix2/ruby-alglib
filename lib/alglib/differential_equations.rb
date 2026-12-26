# frozen_string_literal: true

module Alglib
  # Return [points, solution, report]. The block receives (y, x) and returns dy/dx.
  def self.solve_ode(initial, points, tolerance: 1e-8, step: 0.0, &derivative)
    raise ArgumentError, 'a derivative block is required' unless derivative

    state = Raw.odesolverrkck(initial, points, tolerance, step)
    Raw.odesolversolve(state, derivative)
    Raw.odesolverresults(state)
  end
end
