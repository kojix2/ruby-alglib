# frozen_string_literal: true

require_relative '../test_helper'

class DecompositionsTest < Test::Unit::TestCase
  A = [[4, 2].freeze, [2, 5].freeze].freeze

  def test_inverse_and_lu_reuse
    [A, [[4, 2i], [-2i, 5]]].each do |matrix|
      factor = Alglib.lu(matrix)
      assert_in_delta 16, Alglib.determinant(matrix).real, DELTA
      assert_equal Alglib.determinant(matrix), factor.determinant
      assert_close [[1, 0], [0, 1]], Alglib.multiply(matrix, factor.inverse.first)
      assert_close factor.inverse.first, Alglib.inverse(matrix).first
      assert_close [3, 4], Alglib.multiply(matrix, factor.solve([3, 4]).first)
      assert_close matrix, Alglib.multiply(matrix, factor.solve(matrix).first)
    end
    inverse, report = Alglib.inverse([[1, 2], [2, 4]])
    assert_nil inverse
    assert_operator report.terminationtype, :<, 0
    assert_raise(ArgumentError) { Alglib.determinant([[1, 2]]) }
  end

  def test_triangular_and_positive_definite
    [A, [[4, 2i], [-2i, 5]]].each do |matrix|
      l = Alglib.cholesky(matrix)
      u = Alglib.cholesky(matrix, upper: true)
      assert_equal 0, l[0][1]
      assert_close matrix, Alglib.multiply(l, u)
      assert_close Alglib.inverse(matrix).first, Alglib.inverse_cholesky(l).first
      assert_close Alglib.inverse(matrix).first, Alglib.inverse_cholesky(u, upper: true).first
      assert_close [1, 2], Alglib.solve_cholesky(l, Alglib.multiply(matrix, [1, 2])).first
      assert_close [[1, 0], [0, 1]], Alglib.solve_cholesky(u, matrix, upper: true).first
      reduction = Alglib.tridiagonal(matrix)
      spectrum, = Alglib.tridiagonal_eigen(reduction.diagonal, reduction.off_diagonal)
      assert_close Alglib.eigen(matrix).first.values, spectrum.values
      b = Alglib.multiply(u, [1, 2])
      assert_close [1, 2], Alglib.solve_triangular(u, b, upper: true)
      assert_close [[1, 0], [0, 1]], Alglib.solve_positive_definite(matrix, matrix).first
    end
    assert_nil Alglib.cholesky([[1, 2], [2, 1]])
    assert_raise(ArgumentError) { Alglib.cholesky([[1, 0], [1, 1]]) }
  end

  def test_orthogonal_reductions
    [true, false].each do |economy|
      [[[1, 2, 3], [2, 1, 0]], [[1, 2i], [3, 4], [2, 3]]].each do |matrix|
        qr = Alglib.qr(matrix, economy: economy)
        lq = Alglib.lq(matrix, economy: economy)
        assert_close matrix, Alglib.multiply(qr.q, qr.r)
        assert_close matrix, Alglib.multiply(lq.l, lq.q)
      end
    end
    matrix = [[1, 2, 3], [4, 5, 6], [7, 8, 9]]
    [Alglib.hessenberg(matrix), Alglib.schur(matrix)].each do |h, q|
      assert_close matrix, Alglib.multiply(Alglib.multiply(q, h), q.transpose)
    end
    bd = Alglib.bidiagonal(A)
    assert_close A, Alglib.multiply(Alglib.multiply(bd.q, [[bd.diagonal[0], bd.off_diagonal[0]], [0, bd.diagonal[1]]]), bd.pt)
  end

  def test_eigenpairs
    [A, [[2, 1i], [-1i, 2]], [[0, -1], [1, 0]]].each do |a|
      result, report = Alglib.eigen(a)
      assert_predicate report, :success?
      result.values.zip(result.vectors.transpose).each do |value, vector|
        assert_close vector.map { |v| v * value }, Alglib.multiply(a, vector)
      end
    end
    assert_close [3], Alglib.eigen([[2, 1i], [-1i, 2]], indices: [1, 1]).first.values
    assert_close [1], Alglib.eigen([[2, 1], [1, 2]], interval: [0, 2]).first.values
    assert_close [1, 1], Alglib.eigen(A, metric: A).first.values
    assert_close [1, 3], Alglib.tridiagonal_eigen([2, 2], [1]).first.values
    assert_close [1], Alglib.tridiagonal_eigen([2, 2], [1], indices: [0, 0], vectors: false).first.values
    assert_close [3], Alglib.tridiagonal_eigen([2, 2], [1], interval: [2, 4]).first.values
    assert_raise(ArgumentError) { Alglib.eigen(A, indices: [0, 1], interval: [1, 2]) }
  end

  def test_condition_and_updates
    assert_in_delta 2, Alglib.condition_number([[1, 0], [0, 2]]), DELTA
    assert_in_delta 0.5, Alglib.reciprocal_condition_number([[1i, 0], [0, 2]], norm: :infinity), DELTA
    assert_in_delta 2, Alglib.condition_number([[1, 0], [0, 2], [0, 0]], norm: 2), DELTA
    assert_in_delta 1, Alglib.condition_number(Alglib.random_orthogonal(4), norm: 2), DELTA
    %i[general symmetric positive_definite].each do |kind|
      assert_in_delta 5, Alglib.condition_number(Alglib.random_matrix(4, kind: kind, condition: 5), norm: 2), DELTA
      assert_equal 4, Alglib.random_matrix(4, kind: kind, condition: 5, complex: true).size
    end
    u = [2, 1]
    changed = Alglib.rank_one_update(A, u, u)
    assert_close [[8, 4], [4, 6]], changed
    assert_close Alglib.inverse(changed).first, Alglib.update_inverse(Alglib.inverse(A).first, u, u)
    assert_close Alglib.cholesky(changed), Alglib.update_cholesky(Alglib.cholesky(A), u)
  end

  def test_sparse_storage_and_products
    s = Alglib.sparse_from_entries(2, 3, [[0, 1, 1], [0, 1, 2], [1, 2, 5]])
    assert_equal [[0, 1, 3], [1, 2, 5]], Alglib.sparse_entries(s)
    dense = [[0, 3, 0], [0, 0, 5]]
    assert_equal dense.transpose, Alglib.dense_matrix(Alglib.sparse_transpose(s))
    assert_equal [[0, 6, 0], [0, 0, 15]], Alglib.dense_matrix(Alglib.scale_sparse(s, rows: [2, 3]))
    assert_equal [[0, 9, 0], [0, 0, 20]], Alglib.dense_matrix(Alglib.scale_sparse(s, columns: [1, 3, 4]))
    assert_equal dense, Alglib.dense_matrix(s)
    assert_in_delta 5, Alglib.spectral_norm(s, seed: 42, iterations: 30), DELTA
    [s, dense].each do |a|
      assert_close [6, 15], Alglib.multiply(a, [1, 2, 3])
      assert_close [[6], [15]], Alglib.multiply(a, [[1], [2], [3]])
      assert_close [[0], [3], [10]], Alglib.multiply(a, [[1], [2]], transpose: true)
      assert_close [0, 3, 10], Alglib.multiply(a, [1, 2], transpose: true)
    end
    assert_raise(ArgumentError) { Alglib.leading_eigen(s, count: 1) }
    assert_raise(ArgumentError) { Alglib.dense_matrix(dense) }
    assert_raise(ArgumentError) { Alglib.sparse_from_entries(2, 3, [[1, 3, 7]]) }
  end

  def test_sparse_solvers
    s = Alglib.sparse_matrix(A)
    %i[lu cholesky gmres symmetric_gmres cg].each do |method|
      assert_close [1, 2], Alglib.solve_sparse(s, [8, 12], method: method).first
    end
    %i[lu cholesky].each do |method|
      factor = Alglib.factor_sparse(s, method: method)
      assert_predicate factor, :success?
      assert_close [1, 2], factor.solve([8, 12]).first
    end
    assert_close [1, 2], Alglib.sparse_least_squares(s, [8, 12]).first
    [A, s].each do |matrix|
      assert_close Alglib.eigen(A).first.values.last(1), Alglib.leading_eigen(matrix, count: 1).first.values
    end
    assert_equal A, Alglib.dense_matrix(s)
  end

  private

  def assert_close(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each do |x, y|
      x.is_a?(Array) ? assert_close(x, y) : assert_in_delta(0, (x - y).abs, DELTA)
    end
  end
end
