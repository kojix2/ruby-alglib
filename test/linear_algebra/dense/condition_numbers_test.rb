# frozen_string_literal: true

require_relative '../../test_helper'

class ConditionNumbersTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_square_and_rectangular_condition_numbers
    real = [[4, 0], [0, 8]]
    complex = [[Complex(3, 4), 0], [0, Complex(0, 10)]]
    %i[rmatrixrcond1 rmatrixrcond2 rmatrixrcondinf].each do |method|
      assert_condition 0.5, method, real
      assert_condition 0.0, method, [[4, 0], [0, 0]]
    end
    %i[cmatrixrcond1 cmatrixrcondinf].each do |method|
      assert_condition 0.5, method, complex
    end
    assert_condition 0.5, :rmatrixrcond2rect, [[4, 0, 0], [0, 8, 0]]
    assert_condition 0.5, :rmatrixrcond2rect, [[4, 0], [0, 8], [0, 0]]
    assert_condition 0.5, :rmatrixrcond2, [[4, 0, :unused], [0, 8, :unused]], 2
    assert_raise(ArgumentError) { RAW.rmatrixrcond1([[4, 0, 0], [0, 8, 0]]) }
  end

  def test_lu_condition_numbers_reuse_existing_factors
    real = [[0, 4], [8, 0]]
    complex = [[0, Complex(3, 4)], [Complex(0, 10), 0]]
    RAW.rmatrixlu(real)
    RAW.cmatrixlu(complex)
    %i[rmatrixlurcond1 rmatrixlurcondinf].each { |method| assert_condition 0.5, method, real }
    %i[cmatrixlurcond1 cmatrixlurcondinf].each { |method| assert_condition 0.5, method, complex }
  end

  def test_positive_definite_condition_numbers_and_status_values
    positive = [[4, 0], [999, 8]]
    scaled = positive.map { |row| row.map { |value| value / 16.0 } }
    %i[spdmatrixrcond spdmatrixrcond2 hpdmatrixrcond].each do |method|
      assert_condition 0.5, method, positive, true
      assert_condition 0.5, method, scaled, true
    end
    assert_condition(-1.0, :spdmatrixrcond, [[-1, 0], [0, 2]], true)
    assert_condition 0.0, :spdmatrixrcond2, [[-1, 0], [0, 2]], true

    factor = positive.map(&:dup)
    assert_true RAW.spdmatrixcholesky(factor, true)
    assert_condition 0.5, :spdmatrixcholeskyrcond, factor, true
    assert_condition 0.5, :hpdmatrixcholeskyrcond, factor, true
  end

  def test_triangular_condition_numbers_honor_the_selected_triangle_and_unit_diagonal
    matrix = [[4, 0], [99, 8]]
    methods = %i[rmatrixtrrcond1 rmatrixtrrcond2 rmatrixtrrcondinf cmatrixtrrcond1 cmatrixtrrcondinf]
    methods.each do |method|
      assert_condition 0.5, method, matrix, true, false
      assert_condition 1.0, method, matrix, true, true
      assert_condition 0.0, method, [[0, 0], [7, 8]], true, false
    end
  end

  private

  def assert_condition(expected, method, *arguments)
    assert_in_delta expected, RAW.public_send(method, *arguments), 1e-10
  end
end
