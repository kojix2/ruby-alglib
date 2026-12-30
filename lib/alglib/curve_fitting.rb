# frozen_string_literal: true

module Alglib
  # The model block receives (parameters, feature_row). An optional gradient
  # callable returns the derivatives of the model with respect to the parameters.
  def self.fit_nonlinear_least_squares(features, targets, initial:, diff_step: nil, gradient: nil,
                                       weights: nil, lower: nil, upper: nil, constraints: nil,
                                       step_tolerance: 1e-8, max_iterations: 0, &model)
    raise ArgumentError, 'a model block is required' unless model
    raise ArgumentError, 'gradient must be callable' unless gradient.nil? || gradient.respond_to?(:call)
    raise ArgumentError, 'gradient and diff_step are mutually exclusive' if gradient && !diff_step.nil?

    features = Arguments.matrix!(features, 'features')
    targets = Arguments.vector!(targets, 'targets', size: features.size)
    initial = Arguments.vector!(initial, 'initial parameters')
    step_tolerance = Arguments.nonnegative!(step_tolerance, 'step_tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    w = Arguments.vector!(weights, 'weights', size: features.size) unless weights.nil?
    if gradient
      state = w ? Raw.lsfitcreatewfg(features, targets, w, initial) : Raw.lsfitcreatefg(features, targets, initial)
      evaluate_gradient = ->(parameters, point) { [model.call(parameters, point), gradient.call(parameters, point)] }
    else
      diff_step = 1e-6 if diff_step.nil?
      diff_step = Arguments.positive!(diff_step, 'diff_step')
      state = if w
                Raw.lsfitcreatewf(features, targets, w, initial, diff_step)
              else
                Raw.lsfitcreatef(features, targets, initial, diff_step)
              end
    end
    Raw.lsfitsetbc(state, *OptimizationBounds.normalize(lower, upper, initial.size)) unless lower.nil? && upper.nil?
    apply_linear_constraints(:lsfit, state, constraints, initial.size)
    Raw.lsfitsetcond(state, step_tolerance, max_iterations)
    Raw.lsfitfit(state, model, evaluate_gradient)
    solver_result(*Raw.lsfitresults(state))
  end
end
