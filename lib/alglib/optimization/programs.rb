# frozen_string_literal: true

module Alglib
  # Minimize cost dot x. Box bounds and bounds on matrix*x are optional.
  def self.linear_program(cost, lower: nil, upper: nil, constraints: nil)
    cost = Arguments.vector!(cost, 'cost')
    boxes = OptimizationBounds.normalize(lower, upper, cost.size)
    linear = program_constraints(constraints, cost.size)

    state = Raw.minlpcreate(cost.size)
    Raw.minlpsetcost(state, cost)
    Raw.minlpsetbc(state, *boxes)
    Raw.minlpsetlc2dense(state, *linear) if linear
    Raw.minlpoptimize(state)
    solver_result(*Raw.minlpresults(state))
  end

  # Minimize 1/2 x^T quadratic x + linear dot x.
  def self.quadratic_program(quadratic, linear: nil, lower: nil, upper: nil, constraints: nil)
    quadratic = Arguments.matrix!(quadratic, 'quadratic term')
    size = quadratic.size
    unless quadratic.first.size == size && quadratic == quadratic.transpose
      raise ArgumentError, 'quadratic term must be a symmetric square matrix'
    end
    linear = Arguments.vector!(linear, 'linear term', size: size) unless linear.nil?
    boxes = OptimizationBounds.normalize(lower, upper, size)
    linear_constraints = program_constraints(constraints, size)

    state = Raw.minqpcreate(size)
    Raw.minqpsetquadraticterm(state, quadratic, true)
    Raw.minqpsetlinearterm(state, linear) unless linear.nil?
    Raw.minqpsetbc(state, *boxes)
    Raw.minqpsetlc2dense(state, *linear_constraints) if linear_constraints
    Raw.minqpoptimize(state)
    solver_result(*Raw.minqpresults(state))
  end

  def self.program_constraints(constraints, size)
    return if constraints.nil?

    unless constraints.is_a?(Hash) && constraints.key?(:matrix) && (constraints.keys - %i[matrix lower upper]).empty?
      raise ArgumentError, 'constraints must provide a matrix and optional lower and upper bounds'
    end

    matrix = Arguments.matrix!(constraints.fetch(:matrix), 'constraint matrix', columns: size)
    [matrix, *OptimizationBounds.normalize(constraints[:lower], constraints[:upper], matrix.size)]
  end
  private_class_method :program_constraints
end
