# frozen_string_literal: true

require_relative '../test_helper'

class OptionalArraysTest < Test::Unit::TestCase
  def test_array_defaults_and_explicit_array_output
    input = [1, 2, 3, 4].freeze
    assert_instance_of Array, Alglib.fft(input)
    assert_equal Alglib.fft(input), Alglib.fft(input, output: :array)
    assert_equal [1, 2, 3, 4], input
    assert_equal 1.5, Alglib.sample_mean(values: input, n: 2)
    assert_raise(ArgumentError) { Alglib.fft(input, output: :unknown) }
  end

  def test_unrelated_array_like_objects_are_not_coerced
    object = Object.new
    def object.to_a = raise('unexpected conversion')

    assert_raise(ArgumentError) { Alglib.sample_mean(object) }
    assert_raise(ArgumentError) { Alglib.svd(object) }
    assert_raise(ArgumentError) { Alglib.solve_linear([[2]], object) }
  end

  def test_load_and_run_without_optional_gems
    script = <<~'RUBY'
      require 'alglib'
      abort if defined?(Numo) || defined?(NDAV)
      abort unless Alglib.solve_linear([[2]], [6]).first == [3.0]
      begin
        Alglib.fft([1, 2], output: :numo)
        abort 'expected a missing dependency error'
      rescue LoadError => error
        abort unless error.message.include?('numo-narray-alt')
      end
    RUBY
    assert system(RbConfig.ruby, '-I', File.expand_path('../../lib', __dir__), '-e', script)
  end
end
