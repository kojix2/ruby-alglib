# frozen_string_literal: true

module Alglib
  # Minimize a differentiable function using nonlinear conjugate gradients.
  def self.minimize_cg(initial, diff_step: nil, gradient_tolerance: 1e-6, function_tolerance: 0.0,
                       step_tolerance: 0.0, scale: nil, preconditioner: nil, max_step: nil, initial_step: nil,
                       method: :auto, check_gradient: nil, check_smoothness: false,
                       max_iterations: 0, progress: nil, &objective)
    initial, step, *conditions = minimization_arguments(
      initial, diff_step, gradient_tolerance, function_tolerance, step_tolerance, max_iterations, progress, objective
    )
    state = step ? Raw.mincgcreatef(initial, step) : Raw.mincgcreate(initial)
    Raw.mincgsetcgtype(state, cg_method_code(method)) unless method == :auto
    Raw.mincgsuggeststep(state, Arguments.positive!(initial_step, 'initial_step')) unless initial_step.nil?
    run_scalar_solver(:mincg, state, initial, conditions, objective, progress, step,
                      scale: scale, preconditioner: preconditioner, max_step: max_step,
                      check_gradient: check_gradient, check_smoothness: check_smoothness)
  end

  # BLEIC accepts the same bounds on A*x as linear_program.
  def self.minimize_constrained(initial, lower: nil, upper: nil, constraints: nil, diff_step: nil,
                                gradient_tolerance: 1e-6, function_tolerance: 0.0, step_tolerance: 0.0,
                                scale: nil, preconditioner: nil, max_step: nil,
                                check_gradient: nil, check_smoothness: false,
                                max_iterations: 0, progress: nil, &objective)
    initial, step, *conditions = minimization_arguments(
      initial, diff_step, gradient_tolerance, function_tolerance, step_tolerance, max_iterations, progress, objective
    )
    state = step ? Raw.minbleiccreatef(initial, step) : Raw.minbleiccreate(initial)
    Raw.minbleicsetbc(state, *OptimizationBounds.normalize(lower, upper, initial.size))
    apply_linear_constraints(:minbleic, state, constraints, initial.size)
    run_scalar_solver(:minbleic, state, initial, conditions, objective, progress, step,
                      scale: scale, preconditioner: preconditioner, max_step: max_step,
                      check_gradient: check_gradient, check_smoothness: check_smoothness)
  end

  # Minimize the sum of squared residuals. Supply a residual vector in the block.
  def self.minimize_least_squares(initial, residuals:, method: :lm, jacobian: nil, diff_step: nil,
                                  lower: nil, upper: nil, constraints: nil, step_tolerance: 1e-8,
                                  scale: nil, max_step: nil, check_gradient: nil, nonmonotonic_steps: nil,
                                  difference_formula: nil, acceleration: nil, max_iterations: 0, progress: nil, &evaluate)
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
      unless difference_formula.nil?
        raise ArgumentError, 'difference_formula requires finite differences' if jacobian

        Raw.minlmsetnumdiff(state, difference_formula_code(difference_formula))
      end
      unless acceleration.nil?
        Raw.minlmsetacctype(state, Arguments.boolean!(acceleration, 'acceleration') ? 1 : 0)
      end
      set_scale(:minlm, state, scale, initial.size)
      Raw.minlmsetstpmax(state, Arguments.nonnegative!(max_step, 'max_step')) unless max_step.nil?
      unless nonmonotonic_steps.nil?
        Raw.minlmsetnonmonotonicsteps(state, Arguments.integer!(nonmonotonic_steps, 'nonmonotonic_steps', min: 0))
      end
      Raw.minlmsetbc(state, *bounds)
      apply_linear_constraints(:minlm, state, constraints, initial.size)
      Raw.minlmsetcond(state, tolerance, max_iterations)
      callback = progress_callback(:minlm, state, progress)
      checked_optimization(:minlm, state, !jacobian, check_gradient, false) do
        Raw.minlmoptimize(state, evaluate, derivative, callback)
        solver_result(*Raw.minlmresults(state))
      end
    when :dfolsa, :two_point
      unless [jacobian, diff_step, constraints, max_step, check_gradient, nonmonotonic_steps,
              difference_formula, acceleration].all?(&:nil?)
        raise ArgumentError, 'derivative-free least squares supports only box bounds'
      end
      state = Raw.nlscreatedfo(residuals, initial)
      method == :dfolsa ? Raw.nlssetalgodfolsa(state) : Raw.nlssetalgo2ps(state)
      set_scale(:nls, state, scale, initial.size)
      Raw.nlssetbc(state, *bounds)
      Raw.nlssetcond(state, tolerance, max_iterations)
      Raw.nlsoptimize(state, evaluate, nil, progress_callback(:nls, state, progress))
      solver_result(*Raw.nlsresults(state))
    else raise ArgumentError, 'unknown least-squares algorithm'
    end
  end

  # Differential evolution. With nonlinear bounds, return the objective
  # followed by each constraint value in one array.
  def self.minimize_derivative_free(initial, lower:, upper:, constraints: nil, nonlinear: nil, seed: nil,
                                    epochs: 100, population: 0, scale: nil, profile: nil, progress: nil,
                                    function_tolerance: nil, step_tolerance: nil, penalty: nil, timers: nil,
                                    strategy: nil, crossover: nil, weight: nil, &objective)
    raise ArgumentError, 'an objective block is required' unless objective

    initial = Arguments.vector!(initial, 'initial point')
    Arguments.integer!(epochs, 'epochs', min: 1)
    Arguments.integer!(population, 'population', min: 0)
    state = Raw.mindfcreate(initial)
    configure_program(:mindf, state, initial.size, lower, upper, constraints, nonlinear)
    Raw.mindfsetseed(state, Seeds.native(seed)) unless seed.nil?
    if strategy.nil?
      raise ArgumentError, 'crossover and weight require a fixed strategy' unless crossover.nil? && weight.nil?

      Raw.mindfsetalgogdemo(state, epochs, population)
    else
      raise ArgumentError, 'a fixed strategy cannot use a profile' unless profile.nil?

      code = %i[rand_1 best_2 current_to_best_1].index(strategy)
      raise ArgumentError, 'unknown evolution strategy' unless code

      crossover = Arguments.positive!(crossover, 'crossover')
      weight = Arguments.positive!(weight, 'weight')
      raise ArgumentError, 'expected crossover < 1 and weight < 2' if crossover >= 1 || weight >= 2

      Raw.mindfsetalgogdemofixed(state, epochs, code, crossover, weight, population)
    end
    unless penalty.nil?
      terms = Arguments.vector!(penalty, 'penalty', size: 2)
      raise ArgumentError, 'negative penalty' if terms.any?(&:negative?)

      Raw.mindfsetgdemopenalty(state, *terms)
    end
    Raw.mindfusetimers(state, Arguments.boolean!(timers, 'timers')) unless timers.nil?
    set_scale(:mindf, state, scale, initial.size)
    case profile
    when :quick then Raw.mindfsetgdemoprofilequick(state)
    when :robust then Raw.mindfsetgdemoprofilerobust(state)
    when nil then nil
    else raise ArgumentError, 'unknown differential evolution profile'
    end
    if !step_tolerance.nil?
      ftol = function_tolerance.nil? ? 0.0 : Arguments.nonnegative!(function_tolerance, 'function_tolerance')
      Raw.mindfsetcondfx(state, ftol, Arguments.nonnegative!(step_tolerance, 'step_tolerance'))
    elsif !function_tolerance.nil?
      Raw.mindfsetcondf(state, Arguments.nonnegative!(function_tolerance, 'function_tolerance'))
    end
    Raw.mindfoptimize(state, ->(x) { Array(objective.call(x)) }, progress_callback(:mindf, state, progress))
    solver_result(*Raw.mindfresults(state))
  end

  # Return the objective followed by nonlinear constraints. With diff_step: nil,
  # return [values, jacobian] instead.
  def self.minimize_nonlinear(initial, lower: nil, upper: nil, constraints: nil, nonlinear: nil,
                              method: :sqp, diff_step: 1e-6, step_tolerance: 1e-7, max_iterations: 0,
                              function_tolerance: nil, scale: nil, max_step: nil, progress: nil,
                              radius: nil, max_evaluations: nil, linear_variables: [], hard_constraints: [],
                              difference_formula: nil, check_gradient: nil, check_smoothness: false, &objective)
    initial, step, _, _, tolerance, limit = minimization_arguments(
      initial, diff_step, 0, 0, step_tolerance, max_iterations, nil, objective
    )
    state = step ? Raw.minnlccreatef(initial, step) : Raw.minnlccreate(initial)
    case method
    when :orbit
      raise ArgumentError, 'ORBIT takes a value-only block' if step.nil? || difference_formula

      radius = radius.nil? ? 0.0 : Arguments.nonnegative!(radius, 'radius')
      limit_evals = max_evaluations.nil? ? 0 : Arguments.integer!(max_evaluations, 'max_evaluations', min: 0)
      Raw.minnlcsetalgoorbit(state, radius, limit_evals)
    when :sqp then Raw.minnlcsetalgosqp(state)
    when :interior_point then Raw.minnlcsetalgonlpipm(state)
    when :augmented_lagrangian then Raw.minnlcsetalgoaul2(state, 0)
    when :sl1qp then Raw.minnlcsetalgosl1qp(state)
    when :sl1qp_bfgs then Raw.minnlcsetalgosl1qpbfgs(state)
    when :sqp_bfgs then Raw.minnlcsetalgosqpbfgs(state)
    when :gipm then Raw.minnlcsetalgogipm2(state)
    else raise ArgumentError, 'unknown nonlinear optimization method'
    end
    unless difference_formula.nil?
      raise ArgumentError, 'difference_formula requires finite differences' unless step

      Raw.minnlcsetnumdiff(state, difference_formula_code(difference_formula, five_point: true))
    end
    if method != :orbit && (!radius.nil? || !max_evaluations.nil?)
      raise ArgumentError, 'radius and max_evaluations require :orbit'
    end
    configure_program(:minnlc, state, initial.size, lower, upper, constraints, nonlinear)
    Arguments.indices!(linear_variables, initial.size).each { |i| Raw.minnlcmarkaslinearvar(state, i) }
    count = nonlinear ? (nonlinear[:lower] || nonlinear[:upper]).size : 0
    Arguments.indices!(hard_constraints, count).each { |i| Raw.minnlcmarkashardnlc(state, i, true) }
    set_scale(:minnlc, state, scale, initial.size)
    Raw.minnlcsetstpmax(state, Arguments.nonnegative!(max_step, 'max_step')) unless max_step.nil?
    if function_tolerance.nil?
      Raw.minnlcsetcond(state, tolerance, limit)
    else
      Raw.minnlcsetcond3(state, Arguments.nonnegative!(function_tolerance, 'function_tolerance'), tolerance, limit)
    end
    callback = progress_callback(:minnlc, state, progress)
    checked_optimization(:minnlc, state, step, check_gradient, check_smoothness) do
      Raw.minnlcoptimize(state, ->(x) { Array(objective.call(x)) }, nil, callback)
      solver_result(*Raw.minnlcresults(state))
    end
  end

  # Minimize a nonsmooth objective. Return the objective, equalities and inequalities in order from the
  # block.
  def self.minimize_nonsmooth(initial, lower: nil, upper: nil, constraints: nil, equalities: 0, inequalities: 0,
                              radius: 0.1, penalty: 50.0, diff_step: 1e-6, step_tolerance: 1e-6, max_iterations: 1000,
                              scale: nil, progress: nil, &objective)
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
    set_scale(:minns, state, scale, initial.size)
    Raw.minnsoptimize(state, ->(x) { Array(objective.call(x)) }, nil, progress_callback(:minns, state, progress))
    solver_result(*Raw.minnsresults(state))
  end

  ParetoPoint = Struct.new(:point, :objectives)

  # Approximate the Pareto front. Return a list of points with objective values and the solver report.
  def self.minimize_multiobjective(initial, objectives:, front_size: 20, lower: nil, upper: nil,
                                   constraints: nil, nonlinear: nil, diff_step: 1e-6, step_tolerance: 1e-7,
                                   max_iterations: 0, scale: nil, progress: nil, &objective)
    initial, step, _, _, tolerance, limit = minimization_arguments(
      initial, diff_step, 0, 0, step_tolerance, max_iterations, nil, objective
    )
    Arguments.integer!(objectives, 'objectives', min: 2)
    Arguments.integer!(front_size, 'front_size', min: 2)
    state = step ? Raw.minmocreatef(objectives, initial, step) : Raw.minmocreate(objectives, initial)
    Raw.minmosetalgonbi(state, front_size, true)
    configure_program(:minmo, state, initial.size, lower, upper, constraints, nonlinear)
    Raw.minmosetcond(state, tolerance, limit)
    set_scale(:minmo, state, scale, initial.size)
    Raw.minmooptimize(state, objective, nil, progress_callback(:minmo, state, progress))
    front, _, report = Raw.minmoresults(state)
    return [nil, report] unless report.terminationtype.positive?

    [front.map { |row| ParetoPoint.new(row.take(initial.size), row.last(objectives)) }, report]
  end

  # Branch and bound uses a dense [values, jacobian] callback.
  # Variable neighborhood search (:mivns) needs only values.
  def self.minimize_mixed_integer(initial, integers:, lower:, upper:, constraints: nil, nonlinear: nil,
                                  scale: nil, timeout: nil, gap: nil, constraint_tolerance: nil,
                                  multistarts: nil, subsolver: nil, tree: nil, linear_variables: [],
                                  method: :branch_and_bound, budget: nil, neighborhood: nil, batch_size: nil,
                                  objective_variables: nil, constraint_variables: nil,
                                  step_tolerance: nil, function_tolerance: nil, &objective)
    raise ArgumentError, 'an objective block is required' unless objective

    initial = Arguments.vector!(initial, 'initial point')
    integers = Arguments.indices!(integers, initial.size)
    raise ArgumentError, 'integers must list variable indices' if integers.empty?
    state = Raw.minlpsolvercreate(initial)
    configure_program(:minlpsolver, state, initial.size, lower, upper, constraints, nonlinear, constraint_variables)
    integers.each { |i| Raw.minlpsolversetintkth(state, i) }
    Arguments.indices!(linear_variables, initial.size).each { |i| Raw.minlpsolvermarkaslinearvar(state, i) }
    unless objective_variables.nil?
      mask = Array.new(initial.size, false)
      Arguments.indices!(objective_variables, initial.size).each { |i| mask[i] = true }
      Raw.minlpsolversetobjectivemaskdense(state, mask)
    end
    case method
    when :branch_and_bound
      unless [budget, neighborhood, batch_size].all?(&:nil?)
        raise ArgumentError, 'budget, neighborhood and batch_size require :mivns'
      end
      Raw.minlpsolversetalgobbsync(state, 1)
    when :mivns
      unless [subsolver, tree, step_tolerance, function_tolerance, multistarts, gap].all?(&:nil?)
        raise ArgumentError, 'branch and bound options are incompatible with :mivns'
      end
      Arguments.integer!(budget, 'budget', min: 1)
      neighborhood = neighborhood.nil? ? 6 : Arguments.integer!(neighborhood, 'neighborhood', min: 1)
      batch_size = batch_size.nil? ? 1 : Arguments.integer!(batch_size, 'batch_size', min: 1)
      Raw.minlpsolversetalgomivns(state, budget, neighborhood, batch_size)
      evaluate = ->(x) { Array(objective.call(x)) }
    else raise ArgumentError, 'unknown mixed integer method'
    end
    set_scale(:minlpsolver, state, scale, initial.size)
    Raw.minlpsolversettimeout(state, Arguments.positive!(timeout, 'timeout')) unless timeout.nil?
    Raw.minlpsolversetpdgap(state, Arguments.nonnegative!(gap, 'gap')) unless gap.nil?
    unless constraint_tolerance.nil?
      Raw.minlpsolversetctol(state, Arguments.positive!(constraint_tolerance, 'constraint_tolerance'))
    end
    unless multistarts.nil?
      Raw.minlpsolversetmultistarts(state, Arguments.integer!(multistarts, 'multistarts', min: 1))
    end
    case tree
    when :small then Raw.minlpsolversetbbsyncprofilesmalltree(state)
    when :large then Raw.minlpsolversetbbsyncprofilelargetree(state)
    when nil then nil
    else raise ArgumentError, 'unknown tree profile'
    end
    unless step_tolerance.nil?
      Raw.minlpsolversetsubsolverepsx(state, Arguments.nonnegative!(step_tolerance, 'step_tolerance'))
    end
    unless function_tolerance.nil?
      Raw.minlpsolversetsubsolverepsf(state, Arguments.nonnegative!(function_tolerance, 'function_tolerance'))
    end
    case subsolver
    when :sqp then Raw.minlpsolversetbbsyncsubsolversqp(state)
    when :interior_point then Raw.minlpsolversetbbsyncsubsolveripm(state)
    when nil then nil
    else raise ArgumentError, 'unknown branch and bound subsolver'
    end
    Raw.minlpsolveroptimize(state, evaluate || objective)
    solver_result(*Raw.minlpsolverresults(state))
  end

  def self.configure_program(prefix, state, size, lower, upper, constraints, nonlinear, masks = nil)
    raise ArgumentError, 'constraint_variables requires nonlinear bounds' if !masks.nil? && nonlinear.nil?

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
    if masks.nil?
      Raw.public_send("#{prefix}setnlc2", state, *limits)
    else
      unless masks.is_a?(Array) && masks.size == bounds.size
        raise ArgumentError, 'expected a variable list per nonlinear constraint'
      end
      masks.each_with_index do |indices, i|
        Raw.minlpsolveraddnlc2masked(state, limits.first[i], limits.last[i], Arguments.indices!(indices, size))
      end
    end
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
