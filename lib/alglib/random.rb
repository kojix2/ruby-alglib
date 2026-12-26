# frozen_string_literal: true

module Alglib
  class RandomGenerator
    def initialize(seed: nil)
      @state = if seed.nil?
                 Raw.hqrndrandomize
               else
                 Arguments.integer!(seed, 'seed', min: 0)
                 random = ::Random.new(seed)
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

  def self.random_normal(count = nil)
    random_generator.normal(count)
  end

  def self.random_uniform(count = nil)
    random_generator.uniform(count)
  end
end
