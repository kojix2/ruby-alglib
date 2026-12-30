# frozen_string_literal: true

module Alglib
  # Minimize cost dot x. Box bounds and bounds on matrix*x are optional.
  def self.linear_program(cost, lower: nil, upper: nil, constraints: nil, method: :auto)
    cost = Arguments.vector!(cost, 'cost')
    boxes = OptimizationBounds.normalize(lower, upper, cost.size)

    state = Raw.minlpcreate(cost.size)
    Raw.minlpsetcost(state, cost)
    Raw.minlpsetbc(state, *boxes)
    set_program_constraints(:minlp, state, constraints, cost.size)
    case method
    when :auto then nil
    when :simplex then Raw.minlpsetalgodss(state)
    when :interior_point then Raw.minlpsetalgoipm(state, 1e-8)
    else raise ArgumentError, 'unknown linear programming method'
    end
    Raw.minlpoptimize(state)
    solver_result(*Raw.minlpresults(state))
  end

  # Minimize 1/2 x^T quadratic x + linear dot x.
  def self.quadratic_program(quadratic, linear: nil, lower: nil, upper: nil, constraints: nil,
                             quadratic_constraints: [], initial: nil, method: :auto)
    quadratic, size = quadratic_term(quadratic)
    linear = Arguments.vector!(linear, 'linear term', size: size) unless linear.nil?
    boxes = OptimizationBounds.normalize(lower, upper, size)
    raise ArgumentError, 'expected an array of quadratic constraints' unless quadratic_constraints.is_a?(Array)

    state = Raw.minqpcreate(size)
    if quadratic.is_a?(Raw::SparseMatrix)
      Raw.minqpsetquadratictermsparse(state, quadratic, true)
    else
      Raw.minqpsetquadraticterm(state, quadratic, true)
    end
    Raw.minqpsetlinearterm(state, linear) unless linear.nil?
    Raw.minqpsetstartingpoint(state, Arguments.vector!(initial, 'initial', size: size)) unless initial.nil?
    Raw.minqpsetbc(state, *boxes)
    set_program_constraints(:minqp, state, constraints, size)
    quadratic_constraints.each do |constraint|
      unless constraint.is_a?(Hash) && constraint.key?(:matrix) && (constraint.keys - %i[matrix linear lower upper]).empty?
        raise ArgumentError, 'invalid quadratic constraint'
      end
      matrix, order = quadratic_term(constraint[:matrix])
      raise ArgumentError, 'constraint has wrong order' unless order == size

      vector = Arguments.vector!(constraint.fetch(:linear) { Array.new(size, 0) }, 'linear', size: size)
      lo, hi = OptimizationBounds.normalize([constraint[:lower]], [constraint[:upper]], 1)
      operation = matrix.is_a?(Raw::SparseMatrix) ? :minqpaddqc2 : :minqpaddqc2dense
      Raw.public_send(operation, state, matrix, true, vector, lo.first, hi.first)
    end
    case method
    when :auto
      Raw.minqpsetalgodensegenipm(state, 1e-8) unless quadratic_constraints.empty?
    when :dense then Raw.minqpsetalgodensegenipm(state, 1e-8)
    when :sparse then Raw.minqpsetalgosparsegenipm(state, 1e-8)
    else raise ArgumentError, 'unknown quadratic programming method'
    end
    Raw.minqpoptimize(state)
    solver_result(*Raw.minqpresults(state))
  end

  def self.quadratic_term(matrix)
    if matrix.is_a?(Raw::SparseMatrix)
      raise ArgumentError, 'expected square quadratic term' unless matrix.rows == matrix.columns

      [matrix, matrix.rows]
    else
      matrix = Arguments.square!(matrix, complex: false, hermitian: true)
      [matrix, matrix.size]
    end
  end

  def self.set_program_constraints(prefix, state, constraints, size)
    return if constraints.nil?

    matrix, lower, upper = program_constraints(constraints, size, sparse: true)
    suffix = matrix.is_a?(Raw::SparseMatrix) ? '' : 'dense'
    Raw.public_send("#{prefix}setlc2#{suffix}", state, matrix, lower, upper)
  end

  def self.program_constraints(constraints, size, sparse: false)
    return if constraints.nil?

    unless constraints.is_a?(Hash) && constraints.key?(:matrix) && (constraints.keys - %i[matrix lower upper]).empty?
      raise ArgumentError, 'constraints must provide a matrix and optional lower and upper bounds'
    end

    matrix = constraints[:matrix]
    if sparse && matrix.is_a?(Raw::SparseMatrix)
      raise ArgumentError, 'wrong constraint width' unless matrix.columns == size

      rows = matrix.rows
    else
      matrix = Arguments.matrix!(matrix, 'constraint matrix', columns: size)
      rows = matrix.size
    end
    [matrix, *OptimizationBounds.normalize(constraints[:lower], constraints[:upper], rows)]
  end
  private_class_method :program_constraints, :quadratic_term, :set_program_constraints
end
