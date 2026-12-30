# frozen_string_literal: true

require 'alglib'

# A bootstrap resample draws from the original values with replacement.
data = [10, 12, 11, 14, 13, 9]
generator = Alglib.random_generator(seed: 42)
means = Array.new(500) { Alglib.sample_mean(generator.sample(data, data.size)) }
lower = Alglib.sample_percentile(means, 0.025)
upper = Alglib.sample_percentile(means, 0.975)
raise 'Invalid quantiles' unless data.min <= lower && lower < upper && upper <= data.max

puts "Central 95% of resampled means spans #{lower.round(2)} to #{upper.round(2)}"
