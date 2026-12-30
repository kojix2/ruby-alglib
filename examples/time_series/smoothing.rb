# frozen_string_literal: true

require 'alglib'

readings = [1, 2, 3, 8, 4, 5]
trailing = Alglib.moving_average(readings, window: 3)
exponential = Alglib.exponential_moving_average(readings, alpha: 0.5)
raise 'Wrong window alignment' unless (trailing[3] - 13.0 / 3).abs < 1e-9
raise 'Wrong exponential weight' unless (exponential[3] - 5.125).abs < 1e-9

puts 'reading, trailing mean, exponential mean'
readings.zip(trailing, exponential).each { |row| puts row.map { |v| v.round(3) }.join(', ') }
