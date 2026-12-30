# frozen_string_literal: true

module Alglib
  # Construct CRS directly from zero-based [row, column, value] triples.
  # Repeated entries are added.
  #
  # @example Accumulate contributions to a cell
  #   a = Alglib.sparse_from_entries(2, 2, [[0, 1, 2], [0, 1, 3]])
  #   Alglib.sparse_row(a, 0) # => {1 => 5.0}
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

  # Enumerate stored entries as zero-based row, column and value triples.
  def self.sparse_entries(matrix)
    Arguments.sparse!(matrix)
    Raw.sparseenumerate(matrix)
  end

  # Expand a sparse matrix into an array of dense rows.
  def self.dense_matrix(matrix)
    matrix = Arguments.crs!(matrix)
    Array.new(matrix.rows) { |i| Raw.sparsegetrow(matrix, i) }
  end

  # Return a transposed copy in compressed row storage.
  def self.sparse_transpose(matrix)
    matrix = Arguments.crs!(matrix)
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

  # Return [Z, r, c] such that A = diag(r) * Z * diag(c).
  def self.equilibrate_sparse(matrix, rows: true, columns: true, columns_first: true)
    Arguments.boolean!(rows, 'rows')
    Arguments.boolean!(columns, 'columns')
    Arguments.boolean!(columns_first, 'columns_first')
    copy = convert_sparse(matrix)
    [copy, *Raw.sparsescale(copy, 1, rows, columns, columns_first)]
  end

  # The default distinguishes an absent entry from an explicitly stored zero.
  def self.sparse_fetch(matrix, row, column, default = 0.0)
    Arguments.sparse!(matrix)
    Arguments.integer!(row, 'row', min: 0)
    Arguments.integer!(column, 'column', min: 0)
    raise IndexError, 'entry outside matrix' if row >= matrix.rows || column >= matrix.columns

    Raw.sparseexists(matrix, row, column) ? Raw.sparseget(matrix, row, column) : default
  end

  # Return a sparse Cholesky factor and pivot indices, or two nils if factorization fails.
  def self.pivoted_cholesky(matrix, upper: true)
    Arguments.sparse!(matrix, square: true)
    factor = convert_sparse(matrix)
    success, pivots = Raw.sparsecholeskyp(factor, Arguments.boolean!(upper, 'upper'))
    [success ? factor : nil, pivots]
  end

  # Multiply a vector by the selected sparse triangle or its transpose.
  def self.sparse_triangular_multiply(matrix, vector, upper:, unit: false, transpose: false)
    matrix = Arguments.crs!(matrix, square: true)
    Arguments.boolean!(upper, 'upper')
    Arguments.boolean!(unit, 'unit')
    op = Arguments.boolean!(transpose, 'transpose') ? 1 : 0
    Raw.sparsetrmv(matrix, upper, unit, op, Arguments.vector!(vector, 'vector', size: matrix.rows))
  end

  # Identify the storage format as :crs, :hash or :skyline.
  def self.sparse_format(matrix)
    Arguments.sparse!(matrix)
    return :crs if Raw.sparseiscrs(matrix)
    return :hash if Raw.sparseishash(matrix)
    return :skyline if Raw.sparseissks(matrix)

    raise ArgumentError, 'unknown sparse storage'
  end

  # Copy a sparse matrix to the selected storage format without changing the original.
  def self.convert_sparse(matrix, format: :crs)
    Arguments.sparse!(matrix)
    case format
    when :crs then Raw.sparsecopytocrs(matrix)
    when :skyline then Raw.sparsecopytosks(matrix)
    when :hash then Raw.sparsecopytohash(matrix)
    else raise ArgumentError, 'unknown sparse storage'
    end
  end

  # Return the main diagonal of a rectangular sparse matrix as a dense vector.
  def self.sparse_diagonal(matrix)
    Arguments.sparse!(matrix)
    Array.new([matrix.rows, matrix.columns].min) { |i| Raw.sparsegetdiagonal(matrix, i) }
  end

  # Return a hash from zero-based column indices to stored values for one row.
  def self.sparse_row(matrix, index)
    matrix = Arguments.crs!(matrix)
    Arguments.integer!(index, 'index', min: 0)
    raise ArgumentError, 'index exceeds row count' if index >= matrix.rows

    columns, values = Raw.sparsegetcompressedrow(matrix, index)
    columns.zip(values).to_h
  end

  # Solve a square real sparse system with one right-hand side. CG and GMRES accept an initial point.
  def self.solve_sparse(matrix, rhs, method: :lu, tolerance: 1e-8, max_iterations: 0, restart: 0,
                        initial: nil, preconditioner: nil, residual_update: nil)
    matrix = Arguments.crs!(matrix, square: true)

    rhs = Arguments.vector!(rhs, 'rhs', size: matrix.rows)
    tolerance = Arguments.nonnegative!(tolerance, 'tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    Arguments.integer!(restart, 'restart', min: 0)
    initial = Arguments.vector!(initial, 'initial', size: matrix.rows) unless initial.nil?
    if initial && !%i[cg gmres symmetric_gmres].include?(method)
      raise ArgumentError, 'initial requires an iterative method'
    end
    if method != :cg && (!preconditioner.nil? || !residual_update.nil?)
      raise ArgumentError, 'preconditioner and residual_update require :cg'
    end
    if initial && method != :cg
      solver = Raw.sparsesolvercreate(matrix.rows)
      Raw.sparsesolversetalgogmres(solver, restart)
      Raw.sparsesolversetstartingpoint(solver, initial)
      Raw.sparsesolversetcond(solver, tolerance, max_iterations)
      if method == :gmres
        Raw.sparsesolversolve(solver, matrix, rhs)
      else
        Raw.sparsesolversolvesymmetric(solver, matrix, true, rhs)
      end
      return solver_result(*Raw.sparsesolverresults(solver))
    end
    case method
    when :skyline then solver_result(*Raw.sparsespdsolvesks(convert_sparse(matrix, format: :skyline), true, rhs))
    when :lu then solve_linear(matrix, rhs)
    when :cholesky then solver_result(*Raw.sparsespdsolve(matrix, true, rhs))
    when :gmres then solver_result(*Raw.sparsesolvegmres(matrix, rhs, restart, tolerance, max_iterations))
    when :symmetric_gmres
      solver_result(*Raw.sparsesolvesymmetricgmres(matrix, true, rhs, restart, tolerance, max_iterations))
    when :cg
      state = Raw.lincgcreate(matrix.rows)
      Raw.lincgsetstartingpoint(state, initial) if initial
      case preconditioner
      when :diagonal then Raw.lincgsetprecdiag(state)
      when :unit then Raw.lincgsetprecunit(state)
      when nil then nil
      else raise ArgumentError, 'unknown CG preconditioner'
      end
      unless residual_update.nil?
        Raw.lincgsetrupdatefreq(state, Arguments.integer!(residual_update, 'residual_update', min: 0))
      end
      Raw.lincgsetrestartfreq(state, restart) if restart.positive?
      Raw.lincgsetcond(state, tolerance, max_iterations)
      Raw.lincgsolvesparse(state, matrix, true, rhs)
      solver_result(*Raw.lincgresults(state))
    else raise ArgumentError, 'unknown sparse solver'
    end
  end

  # Minimize the residual norm for a sparse system. The direct method requires positive regularization.
  def self.sparse_least_squares(matrix, rhs, regularization: 0.0, tolerance: 1e-8, max_iterations: 0,
                                method: :lsqr, preconditioner: :unit)
    matrix = Arguments.crs!(matrix)

    rhs = Arguments.vector!(rhs, 'rhs', size: matrix.rows)
    regularization = Arguments.nonnegative!(regularization, 'regularization')
    tolerance = Arguments.nonnegative!(tolerance, 'tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    if method == :direct
      raise ArgumentError, 'direct method needs positive regularization' unless regularization.positive?
      raise ArgumentError, 'preconditioning requires :lsqr' unless preconditioner == :unit

      return solver_result(*Raw.sparsesolvelsreg(matrix, rhs, regularization))
    end
    raise ArgumentError, 'unknown least squares method' unless method == :lsqr

    state = Raw.linlsqrcreate(matrix.rows, matrix.columns)
    case preconditioner
    when :unit then Raw.linlsqrsetprecunit(state)
    when :diagonal then Raw.linlsqrsetprecdiag(state)
    else raise ArgumentError, 'unknown LSQR preconditioner'
    end
    Raw.linlsqrsetlambdai(state, regularization)
    Raw.linlsqrsetcond(state, tolerance, tolerance, max_iterations)
    Raw.linlsqrsolvesparse(state, matrix, rhs)
    solver_result(*Raw.linlsqrresults(state))
  end

  # Estimate the largest singular value of a sparse matrix using randomized starts.
  def self.spectral_norm(matrix, seed: nil, starts: 5, iterations: 10)
    matrix = Arguments.crs!(matrix)
    Arguments.integer!(starts, 'starts', min: 1)
    Arguments.integer!(iterations, 'iterations', min: 1)
    estimator = Raw.normestimatorcreate(matrix.rows, matrix.columns, starts, iterations)
    Raw.normestimatorsetseed(estimator, Seeds.native(seed)) unless seed.nil?
    Raw.normestimatorestimatesparse(estimator, matrix)
    Raw.normestimatorresults(estimator)
  end

  # Return the requested leading eigenpairs and report for a real symmetric dense or sparse matrix.
  def self.leading_eigen(matrix, count:, tolerance: 1e-8, max_iterations: 0)
    leading_eigen_series([matrix], count: count, tolerance: tolerance, max_iterations: max_iterations).first
  end

  # Reuse the previous eigenspace when solving a sequence of related problems.
  def self.leading_eigen_series(matrices, count:, tolerance: 1e-8, max_iterations: 0)
    Arguments.integer!(count, 'count', min: 1)
    tolerance = Arguments.nonnegative!(tolerance, 'tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    state = nil
    order = nil
    matrices.map do |matrix|
      sparse = matrix.is_a?(Raw::SparseMatrix)
      a = sparse ? Arguments.crs!(matrix, square: true) : Arguments.square!(matrix, complex: false, hermitian: true)
      size = sparse ? a.rows : a.size
      if state.nil?
        raise ArgumentError, 'count exceeds matrix order' if count > size

        order = size
        state = Raw.eigsubspacecreate(size, count)
        Raw.eigsubspacesetcond(state, tolerance, max_iterations)
        Raw.eigsubspacesetwarmstart(state, true)
      end
      raise ArgumentError, 'inconsistent matrix order' unless order == size

      operation = sparse ? :eigsubspacesolvesparses : :eigsubspacesolvedenses
      values, vectors, report = Raw.public_send(operation, state, a, true)
      [Eigen.new(values, vectors), report]
    end
  end
end
