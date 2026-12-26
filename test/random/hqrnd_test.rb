# frozen_string_literal: true

require_relative '../test_helper'

class RandomTest < Test::Unit::TestCase
  def test_ruby_normal_sampling_returns_a_value_or_an_array
    assert_predicate Alglib.random_normal, :finite?
    samples = Alglib.random_normal(3)
    assert_equal 3, samples.size
    assert samples.all?(&:finite?)
  end

  def test_two_states_with_the_same_seeds_produce_the_same_sequence
    raw = Alglib::Raw
    first = raw.hqrndseed(17, 29)
    second = raw.hqrndseed(17, 29)
    a = [raw.hqrnduniformi(first, 100), raw.hqrnduniformr(first), raw.hqrndnormal(first)]
    b = [raw.hqrnduniformi(second, 100), raw.hqrnduniformr(second), raw.hqrndnormal(second)]
    assert_equal a, b
    assert_include 0...100, a[0]
    assert_operator a[1], :>, 0
    assert_operator a[1], :<, 1
    assert_predicate a[2], :finite?
    assert_kind_of Alglib::Raw::HQRndState, raw.hqrndrandomize
  end

  def test_seeded_samples_agree_with_r_distribution_functions
    raw = Alglib::Raw
    uniform_state = raw.hqrndseed(17, 29)
    normal_state = raw.hqrndseed(29, 17)
    uniform = Array.new(2048) { raw.hqrnduniformr(uniform_state) }
    normal = raw.hqrndnormalv(normal_state, 2048)
    distance = RReference.evaluate(<<~R, uniform: uniform, normal: normal)
      list(uniform = unname(ks.test(uniform, "punif", exact = FALSE)$statistic),
           normal = unname(ks.test(normal, "pnorm", exact = FALSE)$statistic))
    R

    assert_equal 2048, normal.size
    distance.each { |name, value| assert_operator value, :<, 0.05, "#{name} CDF distance" }
  end

  def test_ruby_seeded_generators_reproduce_both_distributions
    first = Alglib.random_generator(seed: 0)
    second = Alglib.random_generator(seed: 0)
    assert_equal first.uniform(6), second.uniform(6)
    assert_equal first.normal(8), second.normal(8)
    assert_equal [], first.normal(0)
    assert_equal [], first.uniform(0)
    assert_equal Alglib.random_generator(seed: 0).normal(8), Alglib.random_normal(8, seed: 0)
    assert_equal Alglib.random_generator(seed: 0).uniform(6), Alglib.random_uniform(6, seed: 0)
    assert_operator Alglib.random_uniform, :<, 1
    assert_operator Alglib.random_uniform, :>, 0
    assert_raise(ArgumentError) { first.uniform(-1) }
    assert_raise(ArgumentError) { Alglib.random_generator(seed: 'abc') }
    assert_raise(ArgumentError) { Alglib.random_uniform(seed: -1) }
  end

  def test_random_array_shapes_and_distributions
    raw = Alglib::Raw
    state = raw.hqrndseed(17, 29)
    assert_equal 4, raw.hqrndnormalv(state, 4).size
    assert_equal [3, 3], raw.hqrndnormalm(state, 2, 3).map(&:size)
    assert_equal 2, raw.hqrndnormal2(state).size
    assert_operator raw.hqrndexponential(state, 2.0), :>, 0

    x, y = raw.hqrndunit2(state)
    assert_in_delta 1.0, x * x + y * y, 1e-12
    assert_equal 17.0, raw.hqrnddiscrete(state, [17.0, :unused], 1)
    assert_include [1.0, 2.0, 3.0], raw.hqrnddiscrete(state, [1, 2, 3])
    assert_include 1.0..3.0, raw.hqrndcontinuous(state, [1, 2, 3])
    assert_raise(ArgumentError) { raw.hqrnddiscrete(state, [], 1) }
  end
end
