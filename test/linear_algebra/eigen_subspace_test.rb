# frozen_string_literal: true

require_relative '../test_helper'

class EigenSubspaceTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  DIAGONAL = [1, 9, 2, 5, 4, 3].freeze

  def test_dense_and_sparse_solves_reuse_the_same_subspace_state
    state = RAW.eigsubspacecreate(6, 2)
    assert_kind_of RAW::EigenSubspaceState, state
    RAW.eigsubspacesetcond(state, 1e-12, 80)
    upper = diagonal_matrix(DIAGONAL).each_with_index.map do |row, i|
      row.each_with_index.map { |value, j| i > j ? nil : value }
    end
    assert_eigenpairs [9, 5], DIAGONAL, *RAW.eigsubspacesolvedenses(state, upper, true)
    RAW.eigsubspacesetwarmstart(state, true)

    new_diagonal = [2, 11, 1, 7, 3, 5]
    sparse = RAW.sparsecreatecrsfromdense(diagonal_matrix(new_diagonal))
    assert_eigenpairs [11, 7], new_diagonal, *RAW.eigsubspacesolvesparses(state, sparse, false)
    wrong_order = RAW.sparsecreatecrsfromdense([[1]])
    assert_raise(ArgumentError) { RAW.eigsubspacesolvesparses(state, wrong_order, false) }

    RAW.eigsubspacecreatebuf(2, 1, state)
    assert_eigenpairs [6], [4, 6], *RAW.eigsubspacesolvedenses(state, [[4, 0], [0, 6]], true)
  end

  def test_out_of_core_solver_validates_requests_and_accepts_matrix_products
    state = RAW.eigsubspacecreate(6, 2)
    RAW.eigsubspacesetcond(state, 1e-12, 100)
    assert_raise(RuntimeError) { RAW.eigsubspaceooccontinue(state) }
    RAW.eigsubspaceoocstart(state)
    assert_raise(RuntimeError) { RAW.eigsubspaceoocgetrequestdata(state) }
    assert_raise(RuntimeError) { RAW.eigsubspaceoocstop(state) }
    assert_true RAW.eigsubspaceooccontinue(state)
    assert_raise(RuntimeError) { RAW.eigsubspaceooccontinue(state) }
    assert_raise(ArgumentError) { RAW.eigsubspaceoocsendresult(state, [[1]]) }
    send_product(state, DIAGONAL)
    send_product(state, DIAGONAL) while RAW.eigsubspaceooccontinue(state)
    assert_eigenpairs [9, 5], DIAGONAL, *RAW.eigsubspaceoocstop(state)
  end

  def test_fast_subspace_mode_and_buffer_reset
    state = RAW.eigsubspacecreate(6, 1)
    RAW.eigsubspaceoocstart(state)
    assert_true RAW.eigsubspaceooccontinue(state)
    RAW.eigsubspacecreatebuf(6, 2, state)
    assert_raise(RuntimeError) { RAW.eigsubspaceoocgetrequestinfo(state) }
    RAW.eigsubspacesetcond(state, 0.0, 3)
    RAW.eigsubspaceoocstart(state, 1)
    send_product(state, DIAGONAL) while RAW.eigsubspaceooccontinue(state)
    values, vectors, report = RAW.eigsubspaceoocstop(state)
    assert_eigenpairs [9, 5], DIAGONAL, values, vectors, report
    assert_operator report.iterationscount, :>, 0
  end

  private

  def diagonal_matrix(entries)
    entries.each_with_index.map { |value, i| Array.new(entries.size) { |j| i == j ? value : 0 } }
  end

  def send_product(state, diagonal)
    type, columns = RAW.eigsubspaceoocgetrequestinfo(state)
    assert_equal 0, type
    matrix = RAW.eigsubspaceoocgetrequestdata(state)
    assert_equal Array.new(diagonal.length, columns), matrix.map(&:length)
    values = matrix.each_with_index.map { |row, i| row.map { |value| diagonal[i] * value } }
    RAW.eigsubspaceoocsendresult(state, values)
  end

  def assert_eigenpairs(expected, diagonal, values, vectors, report)
    assert_kind_of RAW::EigenSubspaceReport, report
    assert_operator report.iterationscount, :>=, 0
    assert_equal expected.length, values.length
    expected.zip(values).each { |want, got| assert_in_delta want, got, 1e-8 }
    vectors.transpose.each_with_index do |vector, i|
      assert_in_delta 1.0, vector.sum { |value| value**2 }, 1e-9
      vector.each_with_index do |value, j|
        assert_in_delta diagonal[j] * value, values[i] * value, 1e-8
      end
    end
  end
end
