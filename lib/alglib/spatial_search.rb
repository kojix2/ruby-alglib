# frozen_string_literal: true

module Alglib
  class KDTree
    Neighbor = Struct.new(:point, :distance, :tag)
    NORMS = { chebyshev: 0, manhattan: 1, euclidean: 2 }.freeze
    private_constant :NORMS

    def initialize(points, tags: nil, distance: :euclidean)
      points = Arguments.matrix!(points, 'points')
      @dimension = points.first.size
      norm = NORMS.fetch(distance) { raise ArgumentError, 'unknown distance metric' }
      indices = (0...points.size).to_a
      unless tags.nil? || (tags.is_a?(Array) && tags.size == points.size)
        raise ArgumentError, 'tags must provide one entry per point'
      end

      @tags = tags ? tags.dup : indices
      @tree = Raw.kdtreebuildtagged(points, indices, @dimension, 0, norm)
    end

    def nearest(point, count: 1)
      Arguments.integer!(count, 'count', min: 1)
      query(point, :kdtreetsqueryknn, count)
    end

    def within_radius(point, radius:)
      radius = Arguments.positive!(radius, 'radius')
      query(point, :kdtreetsqueryrnn, radius)
    end

    private

    def query(point, operation, limit)
      point = Arguments.vector!(point, 'query point', size: @dimension)
      buffer = Raw.kdtreecreaterequestbuffer(@tree)
      return [] if Raw.public_send(operation, @tree, buffer, point, limit).zero?

      points = Raw.kdtreetsqueryresultsx(@tree, buffer)
      distances = Raw.kdtreetsqueryresultsdistances(@tree, buffer)
      raise FloatDomainError, 'spatial search produced a nonfinite distance' unless distances.all?(&:finite?)

      indices = Raw.kdtreetsqueryresultstags(@tree, buffer)
      points.zip(distances, indices).map { |coordinates, distance, index| Neighbor.new(coordinates, distance, @tags.fetch(index)) }
    end
  end

  def self.kd_tree(points, tags: nil, distance: :euclidean)
    KDTree.new(points, tags: tags, distance: distance)
  end
end
