# frozen_string_literal: true

require 'alglib'

# The log density of a standard normal, up to an additive constant.
stream = Alglib.mcmc_batches([0], epochs: 50, walkers: 8, burn_in: 20, seed: 42) do |(x)|
  -0.5 * x**2
end
# Keep two successive batches from the same chain.
samples = stream.take(2).flat_map { |batch, _report| batch.points.map(&:first) }
raise 'Missing samples' unless samples.size == 800 && samples.all?(&:finite?)

puts "Mean of #{samples.size} draws = #{Alglib.sample_mean(samples).round(3)}"
