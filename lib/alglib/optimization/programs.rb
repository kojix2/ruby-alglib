# frozen_string_literal: true

module Alglib
  # Minimize cost dot x. Box bounds and bounds on matrix*x are optional.
  def self.linear_program(cost, lower: nil, upper: nil, constraints: nil, method: :auto, scale: nil)
    cost = Arguments.vector!(cost, 'cost')
    boxes = OptimizationBounds.normalize(lower, upper, cost.size)

    state = Raw.minlpcreate(cost.size)
    set_scale(:minlp, state, scale, cost.size)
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
                             quadratic_constraints: [], cones: [], initial: nil, method: :auto, scale: nil, origin: nil)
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
    Raw.minqpsetorigin(state, Arguments.vector!(origin, 'origin', size: size)) unless origin.nil?
    scale == :auto ? Raw.minqpsetscaleautodiag(state) : set_scale(:minqp, state, scale, size)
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
    raise ArgumentError, 'expected an array of cones' unless cones.is_a?(Array)
    if !cones.empty? && !%i[auto dense sparse hybrid].include?(method)
      raise ArgumentError, 'cones require a general interior point method'
    end
    cones.each { |cone| add_cone(state, size, cone) }
    case method
    when :auto
      Raw.minqpsetalgodensegenipm(state, 1e-8) unless quadratic_constraints.empty? && cones.empty?
    when :dense then Raw.minqpsetalgodensegenipm(state, 1e-8)
    when :sparse then Raw.minqpsetalgosparsegenipm(state, 1e-8)
    when :hybrid then Raw.minqpsetalgohybridgenipm(state, 1e-8, 0, 0)
    when :dense_ipm then Raw.minqpsetalgodenseipm(state, 1e-8)
    when :sparse_ipm then Raw.minqpsetalgosparseipm(state, 1e-8)
    when :augmented_lagrangian then Raw.minqpsetalgodenseaul(state, 1e-8, 1000, 8)
    when :quick then Raw.minqpsetalgoquickqp(state, 1e-8, 0.0, 1e-8, 100, true)
    when :sparse_equality then Raw.minqpsetalgosparseecqp(state)
    else raise ArgumentError, 'unknown quadratic programming method'
    end
    Raw.minqpoptimize(state)
    solver_result(*Raw.minqpresults(state))
  end

  # The last coordinate is the cone axis. For a power cone, the final
  # powers.size coordinates instead form the weighted geometric product.
  def self.add_cone(state, size, cone)
    unless cone.is_a?(Hash) && (cone.keys - %i[indices multipliers offsets theta powers]).empty?
      raise ArgumentError, 'invalid cone constraint'
    end
    indices = cone[:indices]
    unless indices.is_a?(Array) && !indices.empty? && indices.all? { |i| i.is_a?(Integer) && i.between?(0, size - 1) }
      raise ArgumentError, 'each cone needs a list of variable indices'
    end
    n = indices.size
    a = Arguments.vector!(cone.fetch(:multipliers) { Array.new(n, 1) }, 'multipliers', size: n)
    c = Arguments.vector!(cone.fetch(:offsets) { Array.new(n, 0) }, 'offsets', size: n)
    theta = Arguments.number!(cone.fetch(:theta, 0), 'theta')
    if cone.key?(:powers)
      powers = Arguments.vector!(cone[:powers], 'powers')
      unless powers.size <= n && powers.all? { |p| p.positive? && p < 1 } && powers.sum <= 1
        raise ArgumentError, 'cone powers must lie in (0, 1) and sum to at most one'
      end
      Raw.minqpaddpowccorthogonal(state, indices, a, c, theta, powers, false)
    else
      Raw.minqpaddsoccorthogonal(state, indices, a, c, theta, false)
    end
  end
  private_class_method :add_cone

  def self.quadratic_term(matrix)
    if matrix.is_a?(Raw::SparseMatrix)
      raise ArgumentError, 'expected square quadratic term' unless matrix.rows == matrix.columns

      [Arguments.crs!(matrix), matrix.rows]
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

      matrix = Arguments.crs!(matrix)
      rows = matrix.rows
    else
      matrix = Arguments.matrix!(matrix, 'constraint matrix', columns: size)
      rows = matrix.size
    end
    [matrix, *OptimizationBounds.normalize(constraints[:lower], constraints[:upper], rows)]
  end
  private_class_method :program_constraints, :quadratic_term, :set_program_constraints
end
