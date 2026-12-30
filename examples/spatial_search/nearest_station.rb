# frozen_string_literal: true

require 'alglib'

locations = [[0, 0], [3, 4], [8, 5]]
stations = Alglib.kd_tree(locations, tags: %w[Port Park Hill])
nearest = stations.nearest([3, 3], count: 2)
raise 'Wrong nearest station' unless nearest.first.tag == 'Park' && nearest.first.distance == 1

nearest.each { |hit| puts "#{hit.tag} is #{hit.distance.round(2)} units away" }
