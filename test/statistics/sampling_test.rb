# frozen_string_literal: true

require_relative '../test_helper'

class SamplingTest < Test::Unit::TestCase
  def test_generator
    rng = Alglib.random_generator(seed: 4)
    assert_equal [3, 3], rng.normal_matrix(2, 3).map(&:size)
    assert_equal 2, rng.normal_pair.size
    assert_in_delta 1, rng.unit_circle.sum { |v| v**2 }, DELTA
    assert rng.integer(5, 10).all? { |v| (0...5).include?(v) }
    assert rng.exponential(10, rate: 2).all?(&:positive?)
    assert_equal [3, 3], rng.sample([3], 2)
    assert rng.sample([3, 1, 2].freeze, 5, continuous: true).all? { |v| v.between?(1, 3) }
    assert_raise(ArgumentError) { rng.integer(0) }
    assert_raise(ArgumentError) { rng.exponential(rate: -2) }
  end

  def test_sampling
    normal = ->(p) { -0.5 * p.sum { |x| x**2 } }
    %i[gaussian stretch walk goodman_weare snooker differential_evolution].each do |method|
      sample, report = Alglib.mcmc([0, 0], epochs: 6, walkers: 8, burn_in: 2, thinning: 2, method: method, seed: 17, &normal)
      assert_operator report.nfev, :>=, 48
      assert_equal 48, sample.points.length
      assert_in_delta normal.call(sample.points.last), sample.log_densities.last, DELTA
    end
    options = { epochs: 10, seed: 0, covariance: [[1]], temperatures: [1, 2] }
    population = [[0], [1], [2]]
    assert_equal Alglib.mcmc(population, **options, &normal).first, Alglib.mcmc(population, **options, &normal).first
    assert_raise(ArgumentError) { Alglib.mcmc([0], epochs: 0, &normal) }
  end
end
