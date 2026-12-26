# frozen_string_literal: true

require_relative '../../test_helper'

class MatrixTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_real_and_complex_lu_determinants_and_inverses
    check_general('r', [[0, 2], [3, 4]], -6)
    check_general('c', [[Complex(1, 1), 2], [1, Complex(3, -1)]], Complex(2, 2))
  end

  def test_explicit_matrix_dimensions_preserve_every_other_element
    values = [[0, 2, 99], [3, 4, 98], [97, 96, 95]]
    assert_in_delta(-6, RAW.rmatrixdet(values, 2), 1e-10)
    pivots = RAW.rmatrixlu(values, 2, 2)
    assert_equal [1, 1], pivots
    assert_equal [99, 98, 95], values.map(&:last)
    assert_equal [97, 96, 95], values.last
    report = RAW.rmatrixluinverse(values, pivots, 2)
    assert_equal 1, report.terminationtype
    assert_equal [99, 98, 95], values.map(&:last)
    assert_equal [97, 96, 95], values.last
    assert_raise(ArgumentError) { RAW.rmatrixludet([[1, 0], [0, 1]], [1, 0]) }
    assert_raise(ArgumentError) { RAW.cmatrixinverse([[1, 2]]) }
  end

  def test_spd_cholesky_and_inverse_use_only_the_upper_triangle
    input = [[4, 1], [999, 3]]
    assert_in_delta 11, RAW.spdmatrixdet(input, true), 1e-10
    factor = input.map(&:dup)
    assert RAW.spdmatrixcholesky(factor, true)
    assert_equal 999, factor[1][0]
    assert_in_delta 11, RAW.spdmatrixcholeskydet(factor), 1e-10
    assert_equal 1, RAW.spdmatrixcholeskyinverse(factor, true).terminationtype
    assert_matrix [[3.0 / 11, -1.0 / 11], [999, 4.0 / 11]], factor

    inverse = input.map(&:dup)
    assert_equal 1, RAW.spdmatrixinverse(inverse, true).terminationtype
    assert_matrix factor, inverse
  end

  def test_hpd_cholesky_and_inverse_use_only_the_lower_triangle
    input = [[4, 999], [Complex(1, -1), 3]]
    factor = input.map(&:dup)
    assert RAW.hpdmatrixcholesky(factor, false)
    assert_equal 999, factor[0][1]
    assert_equal 1, RAW.hpdmatrixcholeskyinverse(factor, false).terminationtype
    assert_matrix [[0.3, 999], [Complex(-0.1, 0.1), 0.4]], factor

    inverse = input.map(&:dup)
    assert_equal 1, RAW.hpdmatrixinverse(inverse, false).terminationtype
    assert_matrix factor, inverse
  end

  def test_triangular_inverse_preserves_unused_entries_on_success
    real = [[2, 999], [3, 4]]
    assert_equal 1, RAW.rmatrixtrinverse(real, false).terminationtype
    assert_matrix [[0.5, 999], [-0.375, 0.25]], real

    complex = [[13, Complex(1, 2)], [999, 17]]
    assert_equal 1, RAW.cmatrixtrinverse(complex, true, true).terminationtype
    assert_matrix [[13, Complex(-1, -2)], [999, 17]], complex
    assert_equal 13, complex[0][0]
    assert_equal 999, complex[1][0]
  end

  def test_singular_inverse_status_and_failed_cholesky
    singular = [[1, 2], [2, 4]]
    report = RAW.rmatrixinverse(singular)
    assert_equal(-3, report.terminationtype)
    assert_equal [[0, 0], [0, 0]], singular
    assert_equal 0, report.r1

    triangular = [[1, 2], [999, 0]]
    assert_equal(-3, RAW.rmatrixtrinverse(triangular, true).terminationtype)
    assert_equal [[0, 0], [0, 0]], triangular

    indefinite = [[1, 3], [999, 1]]
    assert_false RAW.spdmatrixcholesky(indefinite, true)
    assert_equal [[1, 3], [999, 1]], indefinite
    assert_equal(-3, RAW.spdmatrixinverse(indefinite, true).terminationtype)
    assert_equal [[0, 0], [999, 0]], indefinite
    assert_raise(FrozenError) { RAW.rmatrixlu([[1]].freeze) }
  end

  private

  def check_general(kind, input, expected_det)
    det = RAW.public_send("#{kind}matrixdet", input)
    assert_number expected_det, det

    factored = input.map(&:dup)
    pivots = RAW.public_send("#{kind}matrixlu", factored)
    assert_equal 2, pivots.size
    assert_number expected_det, RAW.public_send("#{kind}matrixludet", factored, pivots)
    lu_report = RAW.public_send("#{kind}matrixluinverse", factored, pivots)
    assert_equal 1, lu_report.terminationtype

    inverse = input.map(&:dup)
    report = RAW.public_send("#{kind}matrixinverse", inverse)
    assert_kind_of RAW::MatrixInverseReport, report
    assert_equal 1, report.terminationtype
    assert_operator report.r1, :>, 0
    assert_operator report.rinf, :>, 0
    assert_matrix inverse, factored
    product = input.map do |row|
      inverse.transpose.map { |column| row.zip(column).sum { |left, right| left * right } }
    end
    assert_matrix [[1, 0], [0, 1]], product
  end

  def assert_matrix(expected, actual)
    assert_equal expected.map(&:size), actual.map(&:size)
    expected.zip(actual).each { |left, right| left.zip(right).each { |a, b| assert_number a, b } }
  end

  def assert_number(expected, actual)
    assert_in_delta expected.real, actual.real, 1e-10
    assert_in_delta expected.imag, actual.imag, 1e-10
  end
end
