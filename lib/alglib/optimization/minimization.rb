# frozen_string_literal: true

module Alglib
  # Return [point, report]. With diff_step, the block returns a value.
  # Otherwise the block returns [value, gradient].
  #
  # @example Return a value and its gradient
  #   point, report = Alglib.minimize_lbfgs([0]) do |(x)|
  #     [(x - 2)**2, [2 * (x - 2)]]
  #   end
  #   point.first.round # => 2
  def self.minimize_lbfgs(initial, memory: nil, diff_step: nil,
                          gradient_tolerance: 1e-6, function_tolerance: 0.0, step_tolerance: 0.0,
                          scale: nil, preconditioner: nil, max_step: nil,
                          check_gradient: nil, check_smoothness: false,
                          max_iterations: 0, progress: nil, &objective)
    initial, diff_step, *stopping_conditions = minimization_arguments(
      initial, diff_step, gradient_tolerance, function_tolerance, step_tolerance, max_iterations, progress, objective
    )
    memory = [initial.size, 5].min if memory.nil?
    Arguments.integer!(memory, 'memory', min: 1)
    raise ArgumentError, 'memory cannot exceed the number of variables' if memory > initial.size

    state = diff_step.nil? ? Raw.minlbfgscreate(memory, initial) : Raw.minlbfgscreatef(memory, initial, diff_step)
    run_scalar_solver(:minlbfgs, state, initial, stopping_conditions, objective, progress, diff_step,
                      scale: scale, preconditioner: preconditioner, max_step: max_step,
                      check_gradient: check_gradient, check_smoothness: check_smoothness)
  end

  # Minimize an objective subject to coordinate bounds. A nil bound is open.
  #
  # @example Estimate the derivative within bounds
  #   point, report = Alglib.minimize_bounded([0], upper: [1], diff_step: 1e-5) { |(x)| (x - 2)**2 }
  #   point.first.round # => 1
  def self.minimize_bounded(initial, lower: nil, upper: nil, diff_step: nil, method: :bc, cg_method: :auto,
                            gradient_tolerance: 1e-6, function_tolerance: 0.0, step_tolerance: 0.0,
                            scale: nil, preconditioner: nil, max_step: nil,
                            check_gradient: nil, check_smoothness: false,
                            max_iterations: 0, progress: nil, &objective)
    initial, diff_step, *stopping_conditions = minimization_arguments(
      initial, diff_step, gradient_tolerance, function_tolerance, step_tolerance, max_iterations, progress, objective
    )
    bounds = OptimizationBounds.normalize(lower, upper, initial.size)
    if method == :active_set
      raise ArgumentError, 'active set requires analytic gradients' unless diff_step.nil?

      unless scale.nil? && preconditioner.nil? && check_gradient.nil? && check_smoothness == false
        raise ArgumentError, 'active set does not support scaling, preconditioning or OptGuard'
      end
      state = Raw.minasacreate(initial, *bounds)
      Raw.minasasetalgorithm(state, cg_method_code(cg_method)) unless cg_method == :auto
      Raw.minasasetstpmax(state, Arguments.nonnegative!(max_step, 'max_step')) unless max_step.nil?
      Raw.minasasetcond(state, *stopping_conditions)
      Raw.minasasetxrep(state, true) if progress
      Raw.minasaoptimize(state, objective, progress)
      return solver_result(*Raw.minasaresults(state))
    end
    raise ArgumentError, 'cg_method requires :active_set' unless cg_method == :auto
    raise ArgumentError, 'method must be :bc or :active_set' unless method == :bc

    state = diff_step.nil? ? Raw.minbccreate(initial) : Raw.minbccreatef(initial, diff_step)
    Raw.minbcsetbc(state, *bounds)
    run_scalar_solver(:minbc, state, initial, stopping_conditions, objective, progress, diff_step,
                      scale: scale, preconditioner: preconditioner, max_step: max_step,
                      check_gradient: check_gradient, check_smoothness: check_smoothness)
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
