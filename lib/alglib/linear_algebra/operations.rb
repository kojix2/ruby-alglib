# frozen_string_literal: true

module Alglib
  def self.random_orthogonal(order, complex: false)
    Arguments.integer!(order, 'order', min: 1)
    Arguments.boolean!(complex, 'complex')
    complex ? Raw.cmatrixrndorthogonal(order) : Raw.rmatrixrndorthogonal(order)
  end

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

  def self.solve_triangular(matrix, rhs, upper:, unit: false, transpose: false)
    Arguments.boolean!(upper, 'upper')
    Arguments.boolean!(unit, 'unit')
    op = Arguments.boolean!(transpose, 'transpose') ? 1 : 0
    if matrix.is_a?(Raw::SparseMatrix)
      rhs = Arguments.vector!(rhs, 'rhs', size: matrix.rows)
      return Raw.sparsetrsv(matrix, upper, unit, op, rhs)
    end
    matrix = Arguments.square!(matrix)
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

    def success? = @success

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

  def self.factor_sparse(matrix, method: :lu)
    SparseFactor.new(matrix, method)
  end
end
