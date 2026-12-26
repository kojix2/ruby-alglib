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

    def uniform(count = nil)
      return Raw.hqrnduniformr(@state) if count.nil?

      Arguments.integer!(count, 'count', min: 0)
      Array.new(count) { Raw.hqrnduniformr(@state) }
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
