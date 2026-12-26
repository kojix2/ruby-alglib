# frozen_string_literal: true

require_relative '../test_helper'

class ArrayArgumentsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_real_vector_conversion_preserves_values_through_a_public_api
    values = Array.new(1_000) { |index| index - 500.0 }
    assert_in_delta(-0.5, RAW.samplemean(values), 1e-10)
    assert_in_delta 0.0, RAW.samplemean([]), 1e-10
    assert_in_delta 42.0, RAW.samplemean([42]), 1e-10
  end

  def test_invalid_vector_elements_include_their_index
    [nil, 'a'].each do |value|
      error = assert_raise(ArgumentError) { RAW.samplemean([1.0, value, 3.0]) }
      assert_match(/Element 1 conversion failed/, error.message)
    end
  end

  def test_real_and_complex_matrix_arguments_are_rectangular
    ragged = [[1, 2], [3]]
    %i[rmatrixdet cmatrixdet].each do |method|
      error = assert_raise(ArgumentError) { RAW.public_send(method, ragged) }
      assert_match(/Row 1 size mismatch/, error.message)
    end
    error = assert_raise(ArgumentError) { RAW.rmatrixdet([[1, 2], 3]) }
    assert_match(/Row 1 is not an Array/, error.message)
  end

  def test_invalid_matrix_elements_include_row_and_column
    %i[rmatrixdet cmatrixdet].each do |method|
      error = assert_raise(ArgumentError) { RAW.public_send(method, [[1, 2], [3, 'a']]) }
      assert_match(/Element \(1,1\) conversion failed/, error.message)
    end
  end

  def test_integer_array_conversion_uses_native_integer_width_before_pivot_validation
    matrix = [[1, 0], [0, 1]]
    limit = 1 << ([0].pack('j').bytesize * 8 - 1)
    native_edges = [-limit, limit - 1]
    native_edges.each do |value|
      error = assert_raise(ArgumentError) { RAW.rmatrixludet(matrix, [0, value]) }
      assert_match(/each LU pivot/, error.message)
    end
    [nil, 'a', limit].each do |value|
      error = assert_raise(ArgumentError) { RAW.rmatrixludet(matrix, [0, value]) }
      assert_match(/Element 1 conversion failed/, error.message)
    end
  end

  def test_ruby_arrays_are_the_public_input_without_native_pointer_converters
    assert_equal 3.0, Alglib.sample_mean([2.0, 4.0])
    assert_not_respond_to Alglib, :ruby_array_to_real_1d_array
    assert_not_respond_to RAW, :ruby_array_to_real_1d_array
    assert_predicate Alglib.random_normal, :finite?
    assert_equal 3, Alglib.random_normal(3).size
  end
end
