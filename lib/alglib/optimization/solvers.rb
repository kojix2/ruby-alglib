# frozen_string_literal: true

module Alglib
  # Minimize a differentiable function using nonlinear conjugate gradients.
  def self.minimize_cg(initial, diff_step: nil, gradient_tolerance: 1e-6, function_tolerance: 0.0,
                       step_tolerance: 0.0, max_iterations: 0, progress: nil, &objective)
    initial, step, *conditions = minimization_arguments(
      initial, diff_step, gradient_tolerance, function_tolerance, step_tolerance, max_iterations, progress, objective
    )
    state = step ? Raw.mincgcreatef(initial, step) : Raw.mincgcreate(initial)
    Raw.mincgsetcond(state, *conditions)
    Raw.mincgsetxrep(state, true) if progress
    Raw.mincgoptimize(state, objective, progress)
    solver_result(*Raw.mincgresults(state))
  end

  # BLEIC accepts the same bounds on A*x as linear_program.
  def self.minimize_constrained(initial, lower: nil, upper: nil, constraints: nil, diff_step: nil,
                                gradient_tolerance: 1e-6, function_tolerance: 0.0, step_tolerance: 0.0,
                                max_iterations: 0, progress: nil, &objective)
    initial, step, *conditions = minimization_arguments(
      initial, diff_step, gradient_tolerance, function_tolerance, step_tolerance, max_iterations, progress, objective
    )
    state = step ? Raw.minbleiccreatef(initial, step) : Raw.minbleiccreate(initial)
    Raw.minbleicsetbc(state, *OptimizationBounds.normalize(lower, upper, initial.size))
    apply_linear_constraints(:minbleic, state, constraints, initial.size)
    Raw.minbleicsetcond(state, *conditions)
    Raw.minbleicsetxrep(state, true) if progress
    Raw.minbleicoptimize(state, objective, progress)
    solver_result(*Raw.minbleicresults(state))
  end

  # Minimize the sum of squared residuals. Supply a residual vector in the block.
  def self.minimize_least_squares(initial, residuals:, method: :lm, jacobian: nil, diff_step: nil,
                                  lower: nil, upper: nil, constraints: nil, step_tolerance: 1e-8,
                                  max_iterations: 0, progress: nil, &evaluate)
    raise ArgumentError, 'a residual block is required' unless evaluate
    raise ArgumentError, 'jacobian must be callable' unless jacobian.nil? || jacobian.respond_to?(:call)
    raise ArgumentError, 'progress must be callable' unless progress.nil? || progress.respond_to?(:call)

    initial = Arguments.vector!(initial, 'initial point')
    Arguments.integer!(residuals, 'residuals', min: 1)
    tolerance = Arguments.nonnegative!(step_tolerance, 'step_tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    bounds = OptimizationBounds.normalize(lower, upper, initial.size)
    case method
    when :lm
      if jacobian
        raise ArgumentError, 'jacobian and diff_step are mutually exclusive' unless diff_step.nil?

        state = Raw.minlmcreatevj(residuals, initial)
        derivative = ->(x) { [evaluate.call(x), jacobian.call(x)] }
      else
        step = diff_step.nil? ? 1e-6 : Arguments.positive!(diff_step, 'diff_step')
        state = Raw.minlmcreatev(residuals, initial, step)
      end
      Raw.minlmsetbc(state, *bounds)
      apply_linear_constraints(:minlm, state, constraints, initial.size)
      Raw.minlmsetcond(state, tolerance, max_iterations)
      Raw.minlmsetxrep(state, true) if progress
      Raw.minlmoptimize(state, evaluate, derivative, progress)
      solver_result(*Raw.minlmresults(state))
    when :dfolsa, :two_point
      unless jacobian.nil? && diff_step.nil? && constraints.nil?
        raise ArgumentError, 'derivative-free least squares supports only box bounds'
      end
      state = Raw.nlscreatedfo(residuals, initial)
      method == :dfolsa ? Raw.nlssetalgodfolsa(state) : Raw.nlssetalgo2ps(state)
      Raw.nlssetbc(state, *bounds)
      Raw.nlssetcond(state, tolerance, max_iterations)
      Raw.nlssetxrep(state, true) if progress
      Raw.nlsoptimize(state, evaluate, nil, progress)
      solver_result(*Raw.nlsresults(state))
    else raise ArgumentError, 'unknown least-squares algorithm'
    end
  end

  # Differential evolution. With nonlinear bounds, return the objective
  # followed by each constraint value in one array.
  def self.minimize_derivative_free(initial, lower:, upper:, constraints: nil, nonlinear: nil, seed: nil,
                                    epochs: 100, population: 0, &objective)
    raise ArgumentError, 'an objective block is required' unless objective

    initial = Arguments.vector!(initial, 'initial point')
    Arguments.integer!(epochs, 'epochs', min: 1)
    Arguments.integer!(population, 'population', min: 0)
    state = Raw.mindfcreate(initial)
    configure_program(:mindf, state, initial.size, lower, upper, constraints, nonlinear)
    Raw.mindfsetseed(state, Seeds.native(seed)) unless seed.nil?
    Raw.mindfsetalgogdemo(state, epochs, population)
    Raw.mindfoptimize(state, ->(x) { Array(objective.call(x)) })
    solver_result(*Raw.mindfresults(state))
  end

  # Return the objective followed by nonlinear constraints. With diff_step: nil,
  # return [values, jacobian] instead.
  def self.minimize_nonlinear(initial, lower: nil, upper: nil, constraints: nil, nonlinear: nil,
                              method: :sqp, diff_step: 1e-6, step_tolerance: 1e-7, max_iterations: 0, &objective)
    initial, step, _, _, tolerance, limit = minimization_arguments(
      initial, diff_step, 0, 0, step_tolerance, max_iterations, nil, objective
    )
    state = step ? Raw.minnlccreatef(initial, step) : Raw.minnlccreate(initial)
    case method
    when :sqp then Raw.minnlcsetalgosqp(state)
    when :interior_point then Raw.minnlcsetalgonlpipm(state)
    else raise ArgumentError, 'method must be :sqp or :interior_point'
    end
    configure_program(:minnlc, state, initial.size, lower, upper, constraints, nonlinear)
    Raw.minnlcsetcond(state, tolerance, limit)
    Raw.minnlcoptimize(state, ->(x) { Array(objective.call(x)) })
    solver_result(*Raw.minnlcresults(state))
  end

  def self.minimize_nonsmooth(initial, lower: nil, upper: nil, constraints: nil, equalities: 0, inequalities: 0,
                              radius: 0.1, penalty: 50.0, diff_step: 1e-6, step_tolerance: 1e-6, max_iterations: 1000,
                              &objective)
    initial, step, _, _, tolerance, limit = minimization_arguments(
      initial, diff_step, 0, 0, step_tolerance, max_iterations, nil, objective
    )
    Arguments.integer!(equalities, 'equalities', min: 0)
    Arguments.integer!(inequalities, 'inequalities', min: 0)
    state = step ? Raw.minnscreatef(initial, step) : Raw.minnscreate(initial)
    Raw.minnssetalgoags(state, Arguments.positive!(radius, 'radius'), Arguments.nonnegative!(penalty, 'penalty'))
    Raw.minnssetbc(state, *OptimizationBounds.normalize(lower, upper, initial.size))
    apply_linear_constraints(:minns, state, constraints, initial.size)
    Raw.minnssetnlc(state, equalities, inequalities)
    Raw.minnssetcond(state, tolerance, limit)
    Raw.minnsoptimize(state, ->(x) { Array(objective.call(x)) })
    solver_result(*Raw.minnsresults(state))
  end

  ParetoPoint = Struct.new(:point, :objectives)

  def self.minimize_multiobjective(initial, objectives:, front_size: 20, lower: nil, upper: nil,
                                   constraints: nil, nonlinear: nil, diff_step: 1e-6, step_tolerance: 1e-7,
                                   max_iterations: 0, &objective)
    initial, step, _, _, tolerance, limit = minimization_arguments(
      initial, diff_step, 0, 0, step_tolerance, max_iterations, nil, objective
    )
    Arguments.integer!(objectives, 'objectives', min: 2)
    Arguments.integer!(front_size, 'front_size', min: 2)
    state = step ? Raw.minmocreatef(objectives, initial, step) : Raw.minmocreate(objectives, initial)
    Raw.minmosetalgonbi(state, front_size, true)
    configure_program(:minmo, state, initial.size, lower, upper, constraints, nonlinear)
    Raw.minmosetcond(state, tolerance, limit)
    Raw.minmooptimize(state, objective)
    front, _, report = Raw.minmoresults(state)
    return [nil, report] unless report.terminationtype.positive?

    [front.map { |row| ParetoPoint.new(row.take(initial.size), row.last(objectives)) }, report]
  end

  # Branch and bound with a dense [values, jacobian] callback.
  def self.minimize_mixed_integer(initial, integers:, lower:, upper:, constraints: nil, nonlinear: nil, &objective)
    raise ArgumentError, 'an objective block is required' unless objective

    initial = Arguments.vector!(initial, 'initial point')
    unless integers.is_a?(Array) && !integers.empty? && integers.all? { |i| i.is_a?(Integer) && i.between?(0, initial.size - 1) }
      raise ArgumentError, 'integers must list variable indices'
    end
    state = Raw.minlpsolvercreate(initial)
    configure_program(:minlpsolver, state, initial.size, lower, upper, constraints, nonlinear)
    integers.uniq.each { |i| Raw.minlpsolversetintkth(state, i) }
    Raw.minlpsolversetalgobbsync(state, 1)
    Raw.minlpsolveroptimize(state, objective)
    solver_result(*Raw.minlpsolverresults(state))
  end

  def self.configure_program(prefix, state, size, lower, upper, constraints, nonlinear)
    Raw.public_send("#{prefix}setbc", state, *OptimizationBounds.normalize(lower, upper, size))
    if prefix == :mindf
      linear = program_constraints(constraints, size)
      Raw.mindfsetlc2dense(state, *linear) if linear
    else
      set_program_constraints(prefix, state, constraints, size)
    end
    return if nonlinear.nil?

    unless nonlinear.is_a?(Hash) && (nonlinear.keys - %i[lower upper]).empty?
      raise ArgumentError, 'nonlinear must contain lower and/or upper bounds'
    end
    bounds = nonlinear[:lower] || nonlinear[:upper]
    raise ArgumentError, 'missing nonlinear bounds' unless bounds.is_a?(Array) && !bounds.empty?

    limits = OptimizationBounds.normalize(nonlinear[:lower], nonlinear[:upper], bounds.size)
    Raw.public_send("#{prefix}setnlc2", state, *limits)
  end

  # Convert two-sided constraints to ALGLIB's signed one-sided rows.
  def self.apply_linear_constraints(prefix, state, constraints, size)
    return if constraints.nil?

    matrix, lower, upper = program_constraints(constraints, size)
    rows = []
    signs = []
    matrix.zip(lower, upper).each do |row, lo, hi|
      if lo == hi
        rows << [*row, lo]
        signs << 0
      else
        if lo.finite?
          rows << [*row, lo]
          signs << 1
        end
        if hi.finite?
          rows << [*row, hi]
          signs << -1
        end
      end
    end
    Raw.public_send("#{prefix}setlc", state, rows, signs) unless rows.empty?
  end
  private_class_method :configure_program, :apply_linear_constraints
end
