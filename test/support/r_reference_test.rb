# frozen_string_literal: true

require_relative '../test_helper'

class RReferenceTest < Test::Unit::TestCase
  def test_arguments_and_result_keep_their_types_and_shapes
    matrix = [[1, 2], [3, Complex(4, -0.25)]]
    result = RReference.evaluate(<<~R, matrix: matrix, missing: [1, nil, 3], n: 1.0 / 3, text: "引用\"\n")
      cat("stdout is available for diagnostics")
      list(matrix = matrix, column = matrix(missing, ncol = 1), one_cell = matrix(n, 1, 1),
           empty_rows = matrix(numeric(), 2, 0), missing = missing, flag = TRUE, text = text)
    R
    assert_equal matrix, result.fetch('matrix')
    assert_equal [[1], [nil], [3]], result.fetch('column')
    assert_equal [[1.0 / 3]], result.fetch('one_cell')
    assert_equal [[], []], result.fetch('empty_rows')
    assert_equal [1, nil, 3], result.fetch('missing')
    assert_equal true, result.fetch('flag')
    assert_equal "引用\"\n", result.fetch('text')
  end

  def test_missing_values_and_special_numbers_are_distinct
    result = RReference.evaluate('list(input = input, result = c(NA, NaN, Inf, -Inf), text = "NaN")',
                                 input: [Float::INFINITY, -Float::INFINITY, Float::NAN])
    missing, nan, positive, negative = result.fetch('result')
    assert_nil missing
    assert_true nan.nan?
    assert_equal [Float::INFINITY, -Float::INFINITY], [positive, negative]
    assert_equal [positive, negative], result.fetch('input').take(2)
    assert_true result.fetch('input').last.nan?
    assert_equal 'NaN', result.fetch('text')
  end

  def test_r_errors_include_the_reference_expression
    error = assert_raise(RReference::Error) { RReference.evaluate('stop("invalid reference")') }
    assert_match(/invalid reference/, error.message)
    assert_match(/R code/, error.message)
  end
end
