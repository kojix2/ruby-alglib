# frozen_string_literal: true

module Alglib
  SVD = Struct.new(:u, :singular_values, :vt)
  SVDReport = Struct.new(:converged) do
    alias success? converged
  end
  SPARSE_PIVOTED_LU = 20
  private_constant :SPARSE_PIVOTED_LU

  # Return [solution, report] for A*x = b. A dense right-hand side may
  # contain several columns. Sparse systems use pivoted LU and take one real right-hand side.
  #
  # @example Solve two right-hand sides at once
  #   x, report = Alglib.solve_linear([[2, 0], [0, 4]], [[4, 6], [8, 4]])
  #   x # => [[2.0, 3.0], [2.0, 1.0]]
  def self.solve_linear(matrix, rhs, output: :array)
    if matrix.is_a?(Raw::SparseMatrix)
      unless matrix.rows.positive? && matrix.rows == matrix.columns
        raise ArgumentError, 'matrix must be nonempty and square'
      end

      rhs = Arguments.vector!(rhs, 'right-hand side', size: matrix.rows)
      # The default augmented solver may return a regularized solution for a singular system.
      return solver_result(*Raw.sparsesolve(Arguments.crs!(matrix), rhs, SPARSE_PIVOTED_LU), output: output)
    end

    matrix = Arguments.square!(matrix)
    rhs = Arguments.rhs!(rhs, matrix.size)
    multiple = rhs.first.is_a?(Array)
    complex = Arguments.complex_values?(matrix) || Arguments.complex_values?(rhs)
    operation = if multiple
                  complex ? :cmatrixsolvem : :rmatrixsolvem
                else
                  complex ? :cmatrixsolve : :rmatrixsolve
                end
    solver_result(*Raw.public_send(operation, matrix, rhs), output: output)
  end

  # Return [solution, report] for a real least-squares problem with one
  # right-hand side. The report describes the null space when rank is deficient.
  def self.least_squares(matrix, rhs, threshold: 0.0, output: :array)
    matrix = Arguments.matrix!(matrix, 'matrix')
    rhs = Arguments.vector!(rhs, 'right-hand side', size: matrix.size)
    threshold = Arguments.in_range!(threshold, 0..1, 'threshold')
    solver_result(*Raw.rmatrixsolvels(matrix, rhs, threshold), output: output)
  end

  # Return [decomposition, report] for a real matrix. By default, the
  # decomposition has economy-size singular vectors and stores V transposed.
  def self.svd(matrix, vectors: :economy, output: :array)
    matrix = Arguments.matrix_input(matrix, 'matrix')
    mode = case vectors
           when :none then 0
           when :economy then 1
           when :full then 2
           else raise ArgumentError, 'vectors must be :none, :economy, or :full'
           end
    success, values, u, vt = Raw.rmatrixsvd(matrix, mode, mode)
    decomposition = SVD.new(*[u, values, vt].map { |a| ArrayInput.output(a, output) }) if success
    [decomposition, SVDReport.new(success)]
  end

  # Convert a rectangular array of real rows to compressed row storage.
  def self.sparse_matrix(matrix)
    matrix = Arguments.matrix!(matrix, 'matrix')
    Raw.sparsecreatecrsfromdense(matrix)
  end
end
