# frozen_string_literal: true

module Alglib
  # Return [point, report]. With diff_step, the block returns a value.
  # Otherwise the block returns [value, gradient].
  def self.minimize_lbfgs(initial, memory: nil, diff_step: nil,
                          gradient_tolerance: 1e-6, function_tolerance: 0.0, step_tolerance: 0.0,
                          max_iterations: 0, progress: nil, &objective)
    initial, diff_step, *stopping_conditions = minimization_arguments(
      initial, diff_step, gradient_tolerance, function_tolerance, step_tolerance, max_iterations, progress, objective
    )
    memory = [initial.size, 5].min if memory.nil?
    Arguments.integer!(memory, 'memory', min: 1)
    raise ArgumentError, 'memory cannot exceed the number of variables' if memory > initial.size

    state = diff_step.nil? ? Raw.minlbfgscreate(memory, initial) : Raw.minlbfgscreatef(memory, initial, diff_step)
    Raw.minlbfgssetcond(state, *stopping_conditions)
    Raw.minlbfgssetxrep(state, true) if progress
    Raw.minlbfgsoptimize(state, objective, progress)
    solver_result(*Raw.minlbfgsresults(state))
  end

  # Minimize an objective subject to coordinate bounds. A nil bound is open.
  def self.minimize_bounded(initial, lower: nil, upper: nil, diff_step: nil, method: :bc,
                            gradient_tolerance: 1e-6, function_tolerance: 0.0, step_tolerance: 0.0,
                            max_iterations: 0, progress: nil, &objective)
    initial, diff_step, *stopping_conditions = minimization_arguments(
      initial, diff_step, gradient_tolerance, function_tolerance, step_tolerance, max_iterations, progress, objective
    )
    bounds = OptimizationBounds.normalize(lower, upper, initial.size)
    if method == :active_set
      raise ArgumentError, 'active set requires analytic gradients' unless diff_step.nil?

      state = Raw.minasacreate(initial, *bounds)
      Raw.minasasetcond(state, *stopping_conditions)
      Raw.minasasetxrep(state, true) if progress
      Raw.minasaoptimize(state, objective, progress)
      return solver_result(*Raw.minasaresults(state))
    end
    raise ArgumentError, 'method must be :bc or :active_set' unless method == :bc

    state = diff_step.nil? ? Raw.minbccreate(initial) : Raw.minbccreatef(initial, diff_step)
    Raw.minbcsetbc(state, *bounds)
    Raw.minbcsetcond(state, *stopping_conditions)
    Raw.minbcsetxrep(state, true) if progress
    Raw.minbcoptimize(state, objective, progress)
    solver_result(*Raw.minbcresults(state))
  end

  def self.minimization_arguments(initial, diff_step, gradient_tolerance, function_tolerance, step_tolerance,
                                  max_iterations, progress, objective)
    raise ArgumentError, 'an objective block is required' unless objective
    raise ArgumentError, 'progress must be callable' unless progress.nil? || progress.respond_to?(:call)

    [Arguments.vector!(initial, 'initial point'),
     diff_step.nil? ? nil : Arguments.positive!(diff_step, 'diff_step'),
     Arguments.nonnegative!(gradient_tolerance, 'gradient_tolerance'),
     Arguments.nonnegative!(function_tolerance, 'function_tolerance'),
     Arguments.nonnegative!(step_tolerance, 'step_tolerance'),
     Arguments.integer!(max_iterations, 'max_iterations', min: 0)]
  end
  private_class_method :minimization_arguments
end
