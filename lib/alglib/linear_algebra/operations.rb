# frozen_string_literal: true

module Alglib
  # Inner products of the rows of a real or complex matrix.
  def self.gram_matrix(matrix)
    a = Arguments.matrix!(matrix, 'matrix', complex: true)
    n = a.size
    result = Array.new(n) { Array.new(n, 0.0) }
    kernel = Arguments.complex_values?(a) ? :cmatrixherk : :rmatrixsyrk
    Raw.public_send(kernel, n, a.first.size, 1, a, 0, 0, 0, 0, result, 0, 0, true)
    n.times { |i| i.times { |j| result[i][j] = result[j][i].conj } }
    result
  end

  # Only the specified triangle contributes to the real symmetric product.
  def self.symmetric_multiply(matrix, rhs, upper: true)
    Arguments.boolean!(upper, 'upper')
    rhs = ArrayInput.array(rhs)
    if matrix.is_a?(Raw::SparseMatrix)
      matrix = Arguments.crs!(matrix, square: true)
      if rhs.is_a?(Array) && rhs.first.is_a?(Array)
        return Raw.sparsesmm(matrix, upper, Arguments.matrix!(rhs, 'rhs', rows: matrix.rows))
      end
      return Raw.sparsesmv(matrix, upper, Arguments.vector!(rhs, 'rhs', size: matrix.rows))
    end

    a = Arguments.square!(matrix, complex: false)
    if rhs.is_a?(Array) && rhs.first.is_a?(Array)
      b = Arguments.matrix!(rhs, 'rhs', rows: a.size)
      return b.transpose.map { |column| symmetric_product(a, upper, column) }.transpose
    end
    symmetric_product(a, upper, Arguments.vector!(rhs, 'rhs', size: a.size))
  end

  def self.symmetric_product(a, upper, x)
    Raw.rmatrixsymv(a.size, 1, a, 0, 0, upper, x, 0, 0, Array.new(a.size, 0.0), 0)
  end
  private_class_method :symmetric_product

  # Return the scalar xᵀ A x using one triangle of a real dense or sparse matrix.
  def self.quadratic_form(matrix, vector, upper: true)
    Arguments.boolean!(upper, 'upper')
    if matrix.is_a?(Raw::SparseMatrix)
      matrix = Arguments.crs!(matrix, square: true)
      return Raw.sparsevsmv(matrix, upper, Arguments.vector!(vector, 'vector', size: matrix.rows))
    end

    a = Arguments.square!(matrix, complex: false)
    Raw.rmatrixsyvmv(a.size, a, 0, 0, upper, Arguments.vector!(vector, 'vector', size: a.size), 0)
  end

  # Copy one triangle of a real matrix across the diagonal and return the completed matrix.
  def self.symmetric_matrix(matrix, upper: true)
    a = Arguments.square!(matrix, complex: false)
    Raw.rmatrixenforcesymmetricity(a, Arguments.boolean!(upper, 'upper'))
  end

  # Update a real factor after replacing selected rows and columns of the original matrix with identity
  # rows and columns.
  def self.fix_cholesky(factor, indices, upper: false)
    a = Arguments.square!(factor, complex: false)
    mask = Array.new(a.size, false)
    Arguments.indices!(indices, a.size).each { |i| mask[i] = true }
    Raw.spdmatrixcholeskyupdatefix(a, Arguments.boolean!(upper, 'upper'), mask)
  end

  # Compute the singular value decomposition of a real bidiagonal matrix given its two diagonals.
  def self.bidiagonal_svd(diagonal, off_diagonal, upper: true, vectors: true)
    d = Arguments.vector!(diagonal, 'diagonal')
    e = Arguments.vector!(off_diagonal, 'off_diagonal', size: d.size - 1, empty: true)
    Arguments.boolean!(upper, 'upper')
    if Arguments.boolean!(vectors, 'vectors')
      identity = Array.new(d.size) { |i| Array.new(d.size) { |j| i == j ? 1 : 0 } }
    end
    success, values, u, _, vt = Raw.rmatrixbdsvd(d, e, upper, true, identity, nil, identity)
    [success ? SVD.new(u, values, vt) : nil, SVDReport.new(success)]
  end

  # Generate a square orthogonal matrix, or a unitary matrix for complex entries.
  def self.random_orthogonal(order, complex: false)
    Arguments.integer!(order, 'order', min: 1)
    Arguments.boolean!(complex, 'complex')
    complex ? Raw.cmatrixrndorthogonal(order) : Raw.rmatrixrndorthogonal(order)
  end

  # Generate a square matrix with a prescribed condition number and optional symmetry or positive
  # definiteness.
  def self.random_matrix(order, condition:, kind: :general, complex: false)
    Arguments.integer!(order, 'order', min: 1)
    Arguments.boolean!(complex, 'complex')
    condition = Arguments.in_range!(condition, 1..Float::INFINITY, 'condition')
    case kind
    when :general then complex ? Raw.cmatrixrndcond(order, condition) : Raw.rmatrixrndcond(order, condition)
    when :symmetric then complex ? Raw.hmatrixrndcond(order, condition) : Raw.smatrixrndcond(order, condition)
    when :positive_definite then complex ? Raw.hpdmatrixrndcond(order, condition) : Raw.spdmatrixrndcond(order, condition)
    else raise ArgumentError, 'unknown matrix kind'
    end
  end

  # Solve a triangular system. Only the specified triangle is used. Sparse inputs take one vector.
  def self.solve_triangular(matrix, rhs, upper:, unit: false, transpose: false)
    Arguments.boolean!(upper, 'upper')
    Arguments.boolean!(unit, 'unit')
    op = Arguments.boolean!(transpose, 'transpose') ? 1 : 0
    if matrix.is_a?(Raw::SparseMatrix)
      matrix = Arguments.crs!(matrix, square: true)
      rhs = Arguments.vector!(rhs, 'rhs', size: matrix.rows)
      return Raw.sparsetrsv(matrix, upper, unit, op, rhs)
    end
    matrix = Arguments.square!(matrix)
    rhs = ArrayInput.array(rhs)
    multiple = rhs.is_a?(Array) && rhs.first.is_a?(Array)
    rhs = if multiple
            Arguments.matrix!(rhs, 'rhs', rows: matrix.size, complex: true)
          else
            Arguments.vector!(rhs, 'rhs', size: matrix.size, complex: true).map { |v| [v] }
          end
    operation = Arguments.complex_values?(matrix) || Arguments.complex_values?(rhs) ? :cmatrixlefttrsm : :rmatrixlefttrsm
    Raw.public_send(operation, matrix.size, rhs.first.size, matrix, 0, 0, upper, unit, op, rhs, 0, 0)
    multiple ? rhs : rhs.map(&:first)
  end

  # Add u*v^T without conjugating v.
  def self.rank_one_update(matrix, u, v)
    a = Arguments.matrix!(matrix, 'matrix', complex: true)
    u = Arguments.vector!(u, 'u', size: a.size, complex: true)
    v = Arguments.vector!(v, 'v', size: a.first.size, complex: true)
    kernel = Arguments.complex_values?([a, u, v]) ? :cmatrixrank1 : :rmatrixrank1
    Raw.public_send(kernel, u.size, v.size, a, 0, 0, u, 0, v, 0)
  end

  # Return the inverse of A + u*v^T from the inverse of A.
  def self.update_inverse(inverse, u, v)
    a = Arguments.square!(inverse, complex: false)
    Raw.rmatrixinvupdateuv(a, Arguments.vector!(u, 'u', size: a.size), Arguments.vector!(v, 'v', size: a.size))
  end

  # Return the updated real Cholesky factor after adding the outer product of u with itself.
  def self.update_cholesky(factor, u, upper: false)
    a = Arguments.square!(factor, complex: false)
    Arguments.boolean!(upper, 'upper')
    Raw.spdmatrixcholeskyupdateadd1(a, upper, Arguments.vector!(u, 'u', size: a.size))
  end

  class SparseFactor
    def initialize(matrix, method)
      Arguments.sparse!(matrix, square: true)

      @factor = Raw.sparsecopytocrs(matrix)
      case method
      when :lu
        @success, @rows, @columns = Raw.sparselu(@factor)
      when :cholesky
        @success = Raw.sparsecholesky(@factor, true)
      else raise ArgumentError, 'expected :lu or :cholesky'
      end
    end

    # Return true when factorization succeeded and the factor can be used for solving.
    def success? = @success

    # Solve for a single right-hand side using the stored factors and return the solution and report.
    def solve(rhs)
      raise ArgumentError, 'factorization failed' unless success?

      rhs = Arguments.vector!(rhs, 'rhs', size: @factor.rows)
      result = if @rows
                 Raw.sparselusolve(@factor, @rows, @columns, rhs)
               else
                 Raw.sparsespdcholeskysolve(@factor, true, rhs)
               end
      solution, report = result
      [report.terminationtype.positive? ? solution : nil, report]
    end
  end

  # Factor a square sparse matrix using LU or Cholesky and retain the factors for repeated solves.
  def self.factor_sparse(matrix, method: :lu)
    SparseFactor.new(matrix, method)
  end
end
