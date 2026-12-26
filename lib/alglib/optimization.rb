# frozen_string_literal: true

module Alglib
  # Return [point, report]. With diff_step, the block returns a value.
  # Otherwise the block returns [value, gradient].
  def self.minimize_lbfgs(initial, memory: nil, diff_step: nil, epsg: 1e-6, epsf: 0.0, epsx: 0.0,
                          max_iterations: 0, progress: nil, &objective)
    check_minimization!(initial, diff_step, epsg, epsf, epsx, max_iterations, progress, objective)
    memory = [initial.size, 5].min if memory.nil?
    Arguments.integer!(memory, 'memory', min: 1)
    raise ArgumentError, 'memory cannot exceed the number of variables' if memory > initial.size

    state = diff_step.nil? ? Raw.minlbfgscreate(memory, initial) : Raw.minlbfgscreatef(memory, initial, diff_step)
    Raw.minlbfgssetcond(state, epsg, epsf, epsx, max_iterations)
    Raw.minlbfgssetxrep(state, true) if progress
    Raw.minlbfgsoptimize(state, objective, progress)
    Arguments.solver_result(*Raw.minlbfgsresults(state))
  end

  # Minimize an objective subject to coordinate bounds. A nil bound is open.
  def self.minimize_bounded(initial, lower: nil, upper: nil, diff_step: nil, epsg: 1e-6, epsf: 0.0, epsx: 0.0,
                            max_iterations: 0, progress: nil, &objective)
    check_minimization!(initial, diff_step, epsg, epsf, epsx, max_iterations, progress, objective)
    bounds = Arguments.bounds!(lower, upper, initial.size)
    state = diff_step.nil? ? Raw.minbccreate(initial) : Raw.minbccreatef(initial, diff_step)
    Raw.minbcsetbc(state, *bounds)
    Raw.minbcsetcond(state, epsg, epsf, epsx, max_iterations)
    Raw.minbcsetxrep(state, true) if progress
    Raw.minbcoptimize(state, objective, progress)
    Arguments.solver_result(*Raw.minbcresults(state))
  end

  # Minimize cost dot x. Box bounds and bounds on matrix*x are optional.
  def self.linear_program(cost, lower: nil, upper: nil, constraints: nil)
    Arguments.vector!(cost, 'cost')
    boxes = Arguments.bounds!(lower, upper, cost.size)
    linear = program_constraints(constraints, cost.size)

    state = Raw.minlpcreate(cost.size)
    Raw.minlpsetcost(state, cost)
    Raw.minlpsetbc(state, *boxes)
    Raw.minlpsetlc2dense(state, *linear) if linear
    Raw.minlpoptimize(state)
    Arguments.solver_result(*Raw.minlpresults(state))
  end

  # Minimize 1/2 x^T quadratic x + linear dot x.
  def self.quadratic_program(quadratic, linear: nil, lower: nil, upper: nil, constraints: nil)
    Arguments.matrix!(quadratic, 'quadratic term')
    size = quadratic.size
    unless quadratic.first.size == size && quadratic == quadratic.transpose
      raise ArgumentError, 'quadratic term must be a symmetric square matrix'
    end
    Arguments.vector!(linear, 'linear term', size: size) unless linear.nil?
    boxes = Arguments.bounds!(lower, upper, size)
    linear_constraints = program_constraints(constraints, size)

    state = Raw.minqpcreate(size)
    Raw.minqpsetquadraticterm(state, quadratic, true)
    Raw.minqpsetlinearterm(state, linear) unless linear.nil?
    Raw.minqpsetbc(state, *boxes)
    Raw.minqpsetlc2dense(state, *linear_constraints) if linear_constraints
    Raw.minqpoptimize(state)
    Arguments.solver_result(*Raw.minqpresults(state))
  end

  def self.check_minimization!(initial, diff_step, epsg, epsf, epsx, max_iterations, progress, objective)
    raise ArgumentError, 'an objective block is required' unless objective
    raise ArgumentError, 'progress must be callable' unless progress.nil? || progress.respond_to?(:call)

    Arguments.vector!(initial, 'initial point')
    Arguments.positive!(diff_step, 'diff_step') unless diff_step.nil?
    { epsg: epsg, epsf: epsf, epsx: epsx }.each do |name, tolerance|
      Arguments.in_range!(tolerance, 0..Float::INFINITY, name)
    end
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
  end
  private_class_method :check_minimization!

  def self.program_constraints(constraints, size)
    return if constraints.nil?

    unless constraints.is_a?(Hash) && constraints.key?(:matrix) && (constraints.keys - %i[matrix lower upper]).empty?
      raise ArgumentError, 'constraints must provide a matrix and optional lower and upper bounds'
    end

    matrix = Arguments.matrix!(constraints.fetch(:matrix), 'constraint matrix', columns: size)
    [matrix, *Arguments.bounds!(constraints[:lower], constraints[:upper], matrix.size)]
  end
  private_class_method :program_constraints
end
