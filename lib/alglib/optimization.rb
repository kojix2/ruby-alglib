# frozen_string_literal: true

module Alglib
  # Return [point, report]. With diff_step, the block returns a value.
  # Otherwise the block returns [value, gradient].
  def self.minimize_lbfgs(initial, memory: [initial.length, 5].min, diff_step: nil,
                          epsg: 1e-6, epsf: 0.0, epsx: 0.0, max_iterations: 0,
                          progress: nil, &objective)
    raise ArgumentError, 'an objective block is required' unless objective

    state = if diff_step.nil?
              Raw.minlbfgscreate(memory, initial)
            else
              Raw.minlbfgscreatef(memory, initial, diff_step)
            end
    Raw.minlbfgssetcond(state, epsg, epsf, epsx, max_iterations)
    Raw.minlbfgssetxrep(state, true) if progress
    Raw.minlbfgsoptimize(state, objective, progress)
    Raw.minlbfgsresults(state)
  end
end
