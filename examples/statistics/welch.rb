# frozen_string_literal: true

require 'alglib'

# Welch's t-test allows unequal population variances.
first = [1, 3, 2, 4]
second = [5, 4, 6, 5]
result = Alglib.t_test(first, second)
reversed = Alglib.t_test(second, first)
raise 'Inconsistent tails' unless (result.less - reversed.greater).abs < 1e-10
raise 'Inconsistent two-sided probability' unless (result.two_sided - 2 * result.less).abs < 1e-10

puts "Two-sided p = #{result.two_sided.round(5)}"
puts "One-sided p for a smaller first mean = #{result.less.round(5)}"
