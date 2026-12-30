# frozen_string_literal: true

require 'alglib'

points = [[0, 0], [1, 0], [1, 1], [2, 2]]
tree = Alglib.kd_tree(points, tags: %i[origin east corner far])
box = tree.within_box([0, 0], [1, 1]).map(&:tag).sort
neighbors = tree.within_radius([0, 0], radius: 1.1, self_match: false).map(&:tag)
raise 'Unexpected region' unless box == %i[corner east origin] && neighbors == [:east]

puts "In the box #{box}, within 1.1 units excluding self #{neighbors}"
