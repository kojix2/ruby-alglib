# frozen_string_literal: true

module Alglib
  # Construct CRS directly from zero-based [row, column, value] triples.
  # Repeated entries are added.
  def self.sparse_from_entries(rows, columns, entries)
    Arguments.integer!(rows, 'rows', min: 1)
    Arguments.integer!(columns, 'columns', min: 1)
    raise ArgumentError, 'entries must be enumerable' unless entries.respond_to?(:each)

    matrix = Raw.sparsecreate(rows, columns)
    entries.each do |entry|
      raise ArgumentError, 'expected [row, column, value]' unless entry.is_a?(Array) && entry.size == 3

      i, j, value = entry
      Arguments.integer!(i, 'row', min: 0)
      Arguments.integer!(j, 'column', min: 0)
      raise ArgumentError, 'entry outside matrix' if i >= rows || j >= columns

      Raw.sparseadd(matrix, i, j, Arguments.number!(value, 'entry'))
    end
    Raw.sparseconverttocrs(matrix)
    matrix
  end

  def self.sparse_entries(matrix)
    Arguments.sparse!(matrix)
    Raw.sparseenumerate(matrix)
  end

  def self.dense_matrix(matrix)
    Arguments.sparse!(matrix)
    Array.new(matrix.rows) { |i| Raw.sparsegetrow(matrix, i) }
  end

  def self.sparse_transpose(matrix)
    Arguments.sparse!(matrix)
    Raw.sparsecopytransposecrs(matrix)
  end

  # Return a scaled copy, leaving the original entries unchanged.
  def self.scale_sparse(matrix, rows: nil, columns: nil)
    Arguments.sparse!(matrix)
    copy = Raw.sparsecopytocrs(matrix)
    rows = Arguments.vector!(rows, 'rows', size: matrix.rows) unless rows.nil?
    columns = Arguments.vector!(columns, 'columns', size: matrix.columns) unless columns.nil?
    if rows && columns
      Raw.sparsemultiplyrowscolsby(copy, rows, columns)
    elsif rows
      Raw.sparsemultiplyrowsby(copy, rows)
    elsif columns
      Raw.sparsemultiplycolsby(copy, columns)
    end
    copy
  end

  def self.solve_sparse(matrix, rhs, method: :lu, tolerance: 1e-8, max_iterations: 0, restart: 0)
    Arguments.sparse!(matrix, square: true)

    rhs = Arguments.vector!(rhs, 'rhs', size: matrix.rows)
    tolerance = Arguments.nonnegative!(tolerance, 'tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    Arguments.integer!(restart, 'restart', min: 0)
    case method
    when :lu then solve_linear(matrix, rhs)
    when :cholesky then solver_result(*Raw.sparsespdsolve(matrix, true, rhs))
    when :gmres then solver_result(*Raw.sparsesolvegmres(matrix, rhs, restart, tolerance, max_iterations))
    when :symmetric_gmres
      solver_result(*Raw.sparsesolvesymmetricgmres(matrix, true, rhs, restart, tolerance, max_iterations))
    when :cg
      state = Raw.lincgcreate(matrix.rows)
      Raw.lincgsetrestartfreq(state, restart) if restart.positive?
      Raw.lincgsetcond(state, tolerance, max_iterations)
      Raw.lincgsolvesparse(state, matrix, true, rhs)
      solver_result(*Raw.lincgresults(state))
    else raise ArgumentError, 'unknown sparse solver'
    end
  end

  def self.sparse_least_squares(matrix, rhs, regularization: 0.0, tolerance: 1e-8, max_iterations: 0)
    Arguments.sparse!(matrix)

    rhs = Arguments.vector!(rhs, 'rhs', size: matrix.rows)
    regularization = Arguments.nonnegative!(regularization, 'regularization')
    tolerance = Arguments.nonnegative!(tolerance, 'tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    state = Raw.linlsqrcreate(matrix.rows, matrix.columns)
    Raw.linlsqrsetprecunit(state)
    Raw.linlsqrsetlambdai(state, regularization)
    Raw.linlsqrsetcond(state, tolerance, tolerance, max_iterations)
    Raw.linlsqrsolvesparse(state, matrix, rhs)
    solver_result(*Raw.linlsqrresults(state))
  end

  def self.spectral_norm(matrix, seed: nil, starts: 5, iterations: 10)
    Arguments.sparse!(matrix)
    Arguments.integer!(starts, 'starts', min: 1)
    Arguments.integer!(iterations, 'iterations', min: 1)
    estimator = Raw.normestimatorcreate(matrix.rows, matrix.columns, starts, iterations)
    Raw.normestimatorsetseed(estimator, Seeds.native(seed)) unless seed.nil?
    Raw.normestimatorestimatesparse(estimator, matrix)
    Raw.normestimatorresults(estimator)
  end

  def self.leading_eigen(matrix, count:, tolerance: 1e-8, max_iterations: 0)
    sparse = matrix.is_a?(Raw::SparseMatrix)
    matrix = sparse ? Arguments.sparse!(matrix, square: true) : Arguments.square!(matrix, complex: false, hermitian: true)
    order = sparse ? matrix.rows : matrix.size
    Arguments.integer!(count, 'count', min: 1)
    raise ArgumentError, 'count exceeds matrix order' if count > order

    tolerance = Arguments.nonnegative!(tolerance, 'tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    state = Raw.eigsubspacecreate(order, count)
    Raw.eigsubspacesetcond(state, tolerance, max_iterations)
    operation = sparse ? :eigsubspacesolvesparses : :eigsubspacesolvedenses
    values, vectors, report = Raw.public_send(operation, state, matrix, true)
    [Eigen.new(values, vectors), report]
  end
end
