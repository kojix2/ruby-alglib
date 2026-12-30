# frozen_string_literal: true

module Alglib
  module Seeds
    module_function

    def random(seed)
      ::Random.new(Arguments.integer!(seed, 'seed', min: 0))
    end

    # ALGLIB uses zero for a random seed and a positive integer for a fixed seed.
    def native(seed)
      seed.nil? ? 0 : random(seed).rand(1..(1 << 30))
    end
  end
  private_constant :Seeds

  class RandomGenerator
    def initialize(seed: nil)
      @state = if seed.nil?
                 Raw.hqrndrandomize
               else
                 random = Seeds.random(seed)
                 Raw.hqrndseed(random.rand(1 << 31), random.rand(1 << 31))
               end
    end

    # Draw one standard normal value or a vector of the requested length.
    def normal(count = nil)
      return Raw.hqrndnormal(@state) if count.nil?

      Arguments.integer!(count, 'count', min: 0)
      count.zero? ? [] : Raw.hqrndnormalv(@state, count)
    end

    # Draw independent standard normal samples as an array of rows.
    def normal_matrix(rows, columns)
      Arguments.integer!(rows, 'rows', min: 1)
      Arguments.integer!(columns, 'columns', min: 1)
      Raw.hqrndnormalm(@state, rows, columns)
    end

    # Draw a pair of independent standard normal values.
    def normal_pair = Raw.hqrndnormal2(@state)

    # Draw a point uniformly on the unit circle and return its two coordinates.
    def unit_circle = Raw.hqrndunit2(@state)

    # Draw a uniform integer in 0...limit or a vector of such integers.
    def integer(limit, count = nil)
      Arguments.integer!(limit, 'limit', min: 1)
      draws(count) { Raw.hqrnduniformi(@state, limit) }
    end

    # Draw one or more exponential variates with the given positive rate.
    def exponential(count = nil, rate: 1.0)
      rate = Arguments.positive!(rate, 'rate')
      draws(count) { Raw.hqrndexponential(@state, rate) }
    end

    # Sample the empirical distribution, optionally interpolating between order statistics.
    def sample(values, count = nil, continuous: false)
      values = Arguments.vector!(values, 'values')
      Arguments.boolean!(continuous, 'continuous')
      return draws(count) { Raw.hqrnddiscrete(@state, values) } unless continuous

      values.sort!
      draws(count) { Raw.hqrndcontinuous(@state, values) }
    end

    # Draw one uniform variate in the unit interval or a vector of variates.
    def uniform(count = nil)
      draws(count) { Raw.hqrnduniformr(@state) }
    end

    private

    def draws(count)
      return yield if count.nil?

      Arguments.integer!(count, 'count', min: 0)
      Array.new(count) { yield }
    end
  end

  # Create a stateful generator. Use a nonnegative integer seed to reproduce a sequence.
  #
  # @example Reproduce a series of draws
  #   rng = Alglib.random_generator(seed: 42)
  #   rng.normal(4) == Alglib.random_normal(4, seed: 42) # => true
  def self.random_generator(seed: nil)
    RandomGenerator.new(seed: seed)
  end

  # Draw one standard normal value or a vector using a fresh generator.
  def self.random_normal(count = nil, seed: nil)
    random_generator(seed: seed).normal(count)
  end

  # Draw one uniform value or a vector in the unit interval using a fresh generator.
  def self.random_uniform(count = nil, seed: nil)
    random_generator(seed: seed).uniform(count)
  end
end
