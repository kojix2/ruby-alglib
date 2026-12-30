# frozen_string_literal: true

module Alglib
  QR = Struct.new(:q, :r)
  LQ = Struct.new(:l, :q)
  Tridiagonal = Struct.new(:q, :diagonal, :off_diagonal)
  Eigen = Struct.new(:values, :vectors)
  Bidiagonal = Struct.new(:q, :diagonal, :off_diagonal, :upper, :pt)
  DecompositionReport = Struct.new(:converged) do
    alias success? converged
  end

  # Compact LU with implicit unit diagonal in L. Pivots record successive row swaps.
  class LU
    attr_reader :factors, :pivots

    def initialize(matrix)
      @factors = Arguments.matrix!(matrix, 'matrix', complex: true)
      @kind = Arguments.complex_values?(@factors) ? 'cmatrix' : 'rmatrix'
      @pivots = Raw.public_send("#{@kind}lu", @factors).freeze
      @factors.each(&:freeze).freeze
    end

    # Compute the determinant from the stored factors and pivots.
    def determinant
      Raw.public_send("#{@kind}ludet", factors, pivots)
    end

    # Return the inverse and report without altering the stored factors.
    def inverse
      copy = factors.map(&:dup)
      report = Raw.public_send("#{@kind}luinverse", copy, pivots)
      [report.terminationtype.positive? ? copy : nil, report]
    end

    # Estimate the reciprocal condition number in the 1-norm or infinity norm.
    def reciprocal_condition_number(norm: 1)
      suffix = { 1 => '1', infinity: 'inf' }.fetch(norm) { raise ArgumentError, 'norm must be 1 or :infinity' }
      Raw.public_send("#{@kind}lurcond#{suffix}", factors)
    end

    # Solve for a vector or columns of right-hand sides. Supply the original matrix for iterative
    # refinement.
    def solve(rhs, original: nil)
      rhs = Arguments.rhs!(rhs, factors.size)
      multiple = rhs.first.is_a?(Array)
      kind = Arguments.complex_values?(rhs) ? 'cmatrix' : @kind
      if original.nil?
        solution, report = Raw.public_send("#{kind}lusolve#{'m' if multiple}", factors, pivots, rhs)
      else
        a = Arguments.matrix!(original, 'original', rows: factors.size, columns: factors.size, complex: true)
        kind = 'cmatrix' if Arguments.complex_values?(a)
        solution, report = Raw.public_send("#{kind}mixedsolve#{'m' if multiple}", a, factors, pivots, rhs)
      end
      [report.terminationtype.positive? ? solution : nil, report]
    end
  end

  # Factor a square real or complex matrix once for repeated solves.
  #
  # @example Reuse a factorization
  #   factor = Alglib.lu([[4, 2], [2, 5]])
  #   x, report = factor.solve([8, 12])
  #   x.map(&:round) # => [1, 2]
  def self.lu(matrix)
    LU.new(matrix)
  end

  # Compute the determinant of a square matrix. Set positive_definite for a real positive definite input.
  def self.determinant(matrix, positive_definite: false)
    Arguments.boolean!(positive_definite, 'positive_definite')
    matrix = Arguments.square!(matrix, hermitian: positive_definite)
    return Raw.spdmatrixdet(matrix, true) if positive_definite && !Arguments.complex_values?(matrix)

    Arguments.complex_values?(matrix) ? Raw.cmatrixdet(matrix) : Raw.rmatrixdet(matrix)
  end

  # Return [inverse, report], with nil for a singular matrix.
  def self.inverse(matrix, positive_definite: false)
    Arguments.boolean!(positive_definite, 'positive_definite')
    matrix = Arguments.square!(matrix, hermitian: positive_definite)
    if positive_definite
      operation = Arguments.complex_values?(matrix) ? :hpdmatrixinverse : :spdmatrixinverse
      return symmetric_inverse(matrix, true, operation)
    end

    report = Arguments.complex_values?(matrix) ? Raw.cmatrixinverse(matrix) : Raw.rmatrixinverse(matrix)
    solver_result(matrix, report)
  end

  # Return the lower triangular factor (upper if requested), or nil on failure.
  def self.cholesky(matrix, upper: false)
    Arguments.boolean!(upper, 'upper')
    matrix = Arguments.square!(matrix, hermitian: true)
    operation = Arguments.complex_values?(matrix) ? :hpdmatrixcholesky : :spdmatrixcholesky
    return unless Raw.public_send(operation, matrix, upper)

    matrix.each_with_index do |row, i|
      row.each_index { |j| row[j] = 0.0 if upper ? j < i : j > i }
    end
  end

  # Solve a symmetric or Hermitian positive definite system by Cholesky factorization. Return the
  # solution and report.
  def self.solve_positive_definite(matrix, rhs)
    matrix = Arguments.square!(matrix, hermitian: true)
    positive_definite_solution(matrix, rhs, true, false)
  end

  # Solve a positive definite system from its triangular Cholesky factor. Return the solution and report.
  def self.solve_cholesky(factor, rhs, upper: false)
    Arguments.boolean!(upper, 'upper')
    positive_definite_solution(Arguments.square!(factor), rhs, upper, true)
  end

  def self.positive_definite_solution(matrix, rhs, upper, factored)
    rhs = Arguments.rhs!(rhs, matrix.size)
    multiple = rhs.first.is_a?(Array)
    kind = Arguments.complex_values?(matrix) || Arguments.complex_values?(rhs) ? 'hpd' : 'spd'
    operation = "#{kind}matrix#{'cholesky' if factored}solve#{'m' if multiple}"
    solver_result(*Raw.public_send(operation, matrix, upper, rhs))
  end
  private_class_method :positive_definite_solution

  # Recover the inverse of the original matrix from its Cholesky factor, with a report.
  def self.inverse_cholesky(factor, upper: false)
    Arguments.boolean!(upper, 'upper')
    a = Arguments.square!(factor)
    operation = Arguments.complex_values?(a) ? :hpdmatrixcholeskyinverse : :spdmatrixcholeskyinverse
    symmetric_inverse(a, upper, operation)
  end

  def self.symmetric_inverse(a, upper, operation)
    report = Raw.public_send(operation, a, upper)
    return [nil, report] unless report.terminationtype.positive?

    a.each_index do |i|
      i.times do |j|
        if upper
          a[i][j] = a[j][i].conj
        else
          a[j][i] = a[i][j].conj
        end
      end
    end
    [a, report]
  end

  private_class_method :symmetric_inverse

  # Compute the determinant of the original real matrix from its Cholesky factor.
  def self.cholesky_determinant(factor)
    Raw.spdmatrixcholeskydet(Arguments.square!(factor, complex: false))
  end

  # Invert the selected triangle and return the inverse and report. Set unit for an implicit unit
  # diagonal.
  def self.triangular_inverse(matrix, upper:, unit: false)
    a = Arguments.square!(matrix)
    Arguments.boolean!(upper, 'upper')
    Arguments.boolean!(unit, 'unit')
    operation = Arguments.complex_values?(a) ? :cmatrixtrinverse : :rmatrixtrinverse
    report = Raw.public_send(operation, a, upper, unit)
    a.each_with_index do |row, i|
      row[i] = 1.0 if unit
      row.each_index { |j| row[j] = 0.0 if upper ? j < i : j > i }
    end
    solver_result(a, report)
  end

  # Estimate the reciprocal condition number. Use kind to specify a triangular matrix, positive definite
  # matrix or Cholesky factor.
  def self.reciprocal_condition_number(matrix, norm: 1, kind: :general, upper: false, unit: false)
    unless kind == :general
      Arguments.boolean!(upper, 'upper')
      Arguments.boolean!(unit, 'unit')
      a = Arguments.square!(matrix, hermitian: kind == :positive_definite)
      complex = Arguments.complex_values?(a)
      suffix = { 1 => '1', 2 => '2', infinity: 'inf' }.fetch(norm) { raise ArgumentError, 'unknown norm' }
      raise ArgumentError, 'unsupported 2-norm' if norm == 2 && (complex || kind == :cholesky)

      case kind
      when :triangular
        return Raw.public_send("#{complex ? 'c' : 'r'}matrixtrrcond#{suffix}", a, upper, unit)
      when :cholesky
        return complex ? Raw.hpdmatrixcholeskyrcond(a, upper) : Raw.spdmatrixcholeskyrcond(a, upper)
      when :positive_definite
        return Raw.spdmatrixrcond2(a, upper) if norm == 2

        return complex ? Raw.hpdmatrixrcond(a, upper) : Raw.spdmatrixrcond(a, upper)
      else raise ArgumentError, 'unknown matrix kind'
      end
    end

    if norm == 2
      matrix = Arguments.matrix!(matrix, 'matrix')
      return matrix.size == matrix.first.size ? Raw.rmatrixrcond2(matrix) : Raw.rmatrixrcond2rect(matrix)
    end

    matrix = Arguments.square!(matrix)
    suffix = { 1 => '1', infinity: 'inf' }.fetch(norm) { raise ArgumentError, 'norm must be 1, 2 or :infinity' }
    kind = Arguments.complex_values?(matrix) ? 'c' : 'r'
    Raw.public_send("#{kind}matrixrcond#{suffix}", matrix)
  end

  # Return the reciprocal of the estimate from Alglib.reciprocal_condition_number, including infinity for
  # a zero estimate.
  def self.condition_number(matrix, **options)
    1.0 / reciprocal_condition_number(matrix, **options)
  end

  # Factor a rectangular matrix as Q times R. Set economy to false for a square Q.
  def self.qr(matrix, economy: true)
    Arguments.boolean!(economy, 'economy')
    a = Arguments.matrix!(matrix, 'matrix', complex: true)
    prefix = Arguments.complex_values?(a) ? 'cmatrixqr' : 'rmatrixqr'
    tau = Raw.public_send(prefix, a)
    size = economy ? [a.size, a.first.size].min : a.size
    QR.new(Raw.public_send("#{prefix}unpackq", a, tau, size), Raw.public_send("#{prefix}unpackr", a).take(size))
  end

  # Factor a rectangular matrix as L times Q. Set economy to false for a square Q.
  def self.lq(matrix, economy: true)
    Arguments.boolean!(economy, 'economy')
    a = Arguments.matrix!(matrix, 'matrix', complex: true)
    prefix = Arguments.complex_values?(a) ? 'cmatrixlq' : 'rmatrixlq'
    tau = Raw.public_send(prefix, a)
    size = economy ? [a.size, a.first.size].min : a.first.size
    l = Raw.public_send("#{prefix}unpackl", a).map { |row| row.take(size) }
    LQ.new(l, Raw.public_send("#{prefix}unpackq", a, tau, size))
  end

  # Reduce a real matrix to bidiagonal form and return Q, the two diagonals, orientation and transposed
  # P.
  def self.bidiagonal(matrix)
    a = Arguments.matrix!(matrix, 'matrix')
    tau_q, tau_p = Raw.rmatrixbd(a)
    upper, diagonal, off_diagonal = Raw.rmatrixbdunpackdiagonals(a)
    Bidiagonal.new(Raw.rmatrixbdunpackq(a, tau_q), diagonal, off_diagonal, upper, Raw.rmatrixbdunpackpt(a, tau_p))
  end

  # Return [H, Q] where A = Q H Q^T.
  def self.hessenberg(matrix)
    a = Arguments.square!(matrix, complex: false)
    tau = Raw.rmatrixhessenberg(a)
    [Raw.rmatrixhessenbergunpackh(a), Raw.rmatrixhessenbergunpackq(a, tau)]
  end

  # Return the real Schur form and its orthogonal basis.
  def self.schur(matrix)
    a = Arguments.square!(matrix, complex: false)
    success, q = Raw.rmatrixschur(a)
    success ? [a, q] : [nil, nil]
  end

  # Right eigenvectors are columns. Symmetric and Hermitian inputs use the
  # self-adjoint solver. indices selects an inclusive pair of sorted indices.
  def self.eigen(matrix, vectors: true, indices: nil, interval: nil, metric: nil)
    a = Arguments.square!(matrix)
    mode = Arguments.boolean!(vectors, 'vectors') ? 1 : 0
    complex = Arguments.complex_values?(a)
    if Arguments.hermitian?(a)
      if !metric.nil?
        raise ArgumentError, 'generalized eigenproblems require real matrices and the full spectrum' if complex || indices || interval

        metric = Arguments.square!(metric, complex: false, hermitian: true)
        raise ArgumentError, 'metric has the wrong order' unless metric.size == a.size

        result = Raw.smatrixgevd(a, true, metric, true, 1, mode)
      else
        result = symmetric_eigen(complex ? 'hmatrixevd' : 'smatrixevd', [a, true], mode, indices, interval)
      end
    else
      raise ArgumentError, 'a Hermitian matrix is required for complex entries, subsets and metrics' if complex || indices || interval || metric

      ok, real, imag, _, right = Raw.rmatrixevd(a, mode)
      if ok
        values = real.zip(imag).map { |r, i| i.zero? ? r : Complex(r, i) }
        right = right.map do |row|
          imag.each_with_index.map do |v, i|
            next row[i] if v.zero?

            v.positive? ? Complex(row[i], row[i + 1]) : Complex(row[i - 1], -row[i])
          end
        end
      end
      result = [ok, values, right]
    end
    eigen_result(*result)
  end

  # Reduce a symmetric or Hermitian matrix to real tridiagonal form.
  def self.tridiagonal(matrix)
    a = Arguments.square!(matrix, hermitian: true)
    prefix = Arguments.complex_values?(a) ? 'hmatrixtd' : 'smatrixtd'
    tau, diagonal, off_diagonal = Raw.public_send(prefix, a, true)
    Tridiagonal.new(Raw.public_send("#{prefix}unpackq", a, true, tau), diagonal, off_diagonal)
  end

  # Solve a real symmetric eigenproblem given the diagonal and one off-diagonal. Return eigenpairs and a
  # report.
  def self.tridiagonal_eigen(diagonal, off_diagonal, vectors: true, indices: nil, interval: nil)
    d = Arguments.vector!(diagonal, 'diagonal')
    e = Arguments.vector!(off_diagonal, 'off_diagonal', size: d.size - 1, empty: true)
    mode = Arguments.boolean!(vectors, 'vectors') ? 2 : 0
    eigen_result(*symmetric_eigen('smatrixtdevd', [d, e], mode, indices, interval))
  end

  def self.symmetric_eigen(prefix, args, mode, indices, interval)
    if !indices.nil?
      raise ArgumentError, 'choose indices or interval' unless interval.nil?
      raise ArgumentError, 'indices must be a pair' unless indices.is_a?(Array) && indices.size == 2

      indices.each { |i| Arguments.integer!(i, 'index', min: 0) }
      unless indices.first <= indices.last && indices.last < args.first.size
        raise ArgumentError, 'invalid eigenvalue indices'
      end
      Raw.public_send("#{prefix}i", *args, *indices, mode)
    elsif !interval.nil?
      bounds = Arguments.vector!(interval, 'interval', size: 2)
      Raw.public_send("#{prefix}r", *args, *bounds, mode)
    else
      Raw.public_send(prefix, *args, mode)
    end
  end

  def self.eigen_result(ok, values, vectors)
    [ok ? Eigen.new(values, vectors) : nil, DecompositionReport.new(ok)]
  end
  private_class_method :symmetric_eigen, :eigen_result

  # Dense matrix times a vector or another matrix. Sparse left operands
  # use the corresponding sparse kernels.
  def self.multiply(matrix, rhs, transpose: false, output: :array)
    ArrayInput.output(matrix_product(matrix, ArrayInput.array(rhs), transpose), output)
  end

  def self.matrix_product(matrix, rhs, transpose)
    Arguments.boolean!(transpose, 'transpose')
    sparse = matrix.is_a?(Raw::SparseMatrix)
    matrix = sparse ? Arguments.crs!(matrix) : Arguments.matrix!(matrix, 'matrix', complex: true)
    m, k = sparse ? [matrix.rows, matrix.columns] : [matrix.size, matrix.first.size]
    m, k = k, m if transpose
    op = transpose ? 1 : 0
    multiple = rhs.is_a?(Array) && rhs.first.is_a?(Array)
    if multiple
      rhs = Arguments.matrix!(rhs, 'rhs', rows: k, complex: !sparse)
      return transpose ? Raw.sparsemtm(matrix, rhs) : Raw.sparsemm(matrix, rhs) if sparse

      n = rhs.first.size
      output = Array.new(m) { Array.new(n, 0.0) }
      kernel = Arguments.complex_values?(matrix) || Arguments.complex_values?(rhs) ? :cmatrixgemm : :rmatrixgemm
      Raw.public_send(kernel, m, n, k, 1, matrix, 0, 0, op, rhs, 0, 0, 0, 0, output, 0, 0)
    else
      rhs = Arguments.vector!(rhs, 'rhs', size: k, complex: !sparse)
      return transpose ? Raw.sparsemtv(matrix, rhs) : Raw.sparsemv(matrix, rhs) if sparse

      kernel = Arguments.complex_values?(matrix) || Arguments.complex_values?(rhs) ? :cmatrixmv : :rmatrixmv
      Raw.public_send(kernel, m, k, matrix, 0, 0, op, rhs, 0, Array.new(m, 0.0), 0)
    end
  end
  private_class_method :matrix_product
end
