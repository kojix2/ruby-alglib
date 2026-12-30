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

    def normal(count = nil)
      return Raw.hqrndnormal(@state) if count.nil?

      Arguments.integer!(count, 'count', min: 0)
      count.zero? ? [] : Raw.hqrndnormalv(@state, count)
    end

    def normal_matrix(rows, columns)
      Arguments.integer!(rows, 'rows', min: 1)
      Arguments.integer!(columns, 'columns', min: 1)
      Raw.hqrndnormalm(@state, rows, columns)
    end

    def normal_pair = Raw.hqrndnormal2(@state)
    def unit_circle = Raw.hqrndunit2(@state)

    def integer(limit, count = nil)
      Arguments.integer!(limit, 'limit', min: 1)
      draws(count) { Raw.hqrnduniformi(@state, limit) }
    end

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

  def self.random_generator(seed: nil)
    RandomGenerator.new(seed: seed)
  end

  def self.random_normal(count = nil, seed: nil)
    random_generator(seed: seed).normal(count)
  end

  def self.random_uniform(count = nil, seed: nil)
    random_generator(seed: seed).uniform(count)
  end
end
