# frozen_string_literal: true

require 'alglib'

# For a symmetric interval covering 95%, leave 2.5% in each tail.
cutoff = Alglib.normal_quantile(0.975)
# Symmetry avoids subtracting a CDF close to one from one.
upper_tail = Alglib.normal_cdf(-cutoff)
raise 'Quantile inversion failed' unless (upper_tail - 0.025).abs < 1e-12

puts "Cutoff #{cutoff.round(5)}, upper tail #{upper_tail.round(4)}"
