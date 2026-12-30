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

    # Save the index, dimension and Ruby tags for restoration with KDTree.from_h.
    def to_h
      { data: Raw.kdtreeserialize(@tree), dimension: @dimension, tags: @tags.dup }
    end

    # Restore a spatial index from a trusted snapshot produced by #to_h.
    def self.from_h(attributes)
      tree = allocate
      tree.send(:restore, attributes)
      tree
    end

    # Return up to count neighbors in increasing distance order. Positive epsilon permits approximate
    # search.
    def nearest(point, count: 1, epsilon: 0.0, self_match: true)
      Arguments.integer!(count, 'count', min: 1)
      epsilon = Arguments.nonnegative!(epsilon, 'epsilon')
      Arguments.boolean!(self_match, 'self_match')
      return query(point, :kdtreetsqueryknn, count, self_match) if epsilon.zero?

      query(point, :kdtreetsqueryaknn, count, epsilon, self_match)
    end

    # Find points within a positive radius. Set sorted to false to skip sorting by distance.
    def within_radius(point, radius:, sorted: true, self_match: true)
      radius = Arguments.positive!(radius, 'radius')
      Arguments.boolean!(sorted, 'sorted')
      Arguments.boolean!(self_match, 'self_match')
      query(point, sorted ? :kdtreetsqueryrnn : :kdtreetsqueryrnnu, radius, self_match)
    end

    # Inclusive bounds. There is no reference point for a box query.
    def within_box(minimum, maximum)
      minimum = Arguments.vector!(minimum, 'minimum', size: @dimension)
      maximum = Arguments.vector!(maximum, 'maximum', size: @dimension)
      raise ArgumentError, 'invalid box bounds' if minimum.zip(maximum).any? { |a, b| a > b }

      buffer = Raw.kdtreecreaterequestbuffer(@tree)
      return [] if Raw.kdtreetsquerybox(@tree, buffer, minimum, maximum).zero?

      indices = Raw.kdtreetsqueryresultstags(@tree, buffer)
      Raw.kdtreetsqueryresultsx(@tree, buffer).zip(indices).map do |point, index|
        Neighbor.new(point, nil, @tags.fetch(index))
      end
    end

    private

    def restore(attributes)
      @dimension = Arguments.integer!(attributes.fetch(:dimension), 'dimension', min: 1)
      @tags = attributes.fetch(:tags).dup
      raise ArgumentError, 'expected tags' unless @tags.is_a?(Array)

      @tree = Raw.kdtreeunserialize(attributes.fetch(:data))
    end

    def query(point, operation, *limits)
      point = Arguments.vector!(point, 'query point', size: @dimension)
      buffer = Raw.kdtreecreaterequestbuffer(@tree)
      return [] if Raw.public_send(operation, @tree, buffer, point, *limits).zero?

      points = Raw.kdtreetsqueryresultsx(@tree, buffer)
      distances = Raw.kdtreetsqueryresultsdistances(@tree, buffer)
      raise FloatDomainError, 'spatial search produced a nonfinite distance' unless distances.all?(&:finite?)

      indices = Raw.kdtreetsqueryresultstags(@tree, buffer)
      points.zip(distances, indices).map { |coordinates, distance, index| Neighbor.new(coordinates, distance, @tags.fetch(index)) }
    end
  end

  # Index point rows for repeated nearest-neighbor, radius and box queries. Tags default to row indices.
  #
  # @example Look up the closest tagged point
  #   tree = Alglib.kd_tree([[0, 0], [3, 4]], tags: [:west, :east])
  #   tree.nearest([2, 4]).first.tag # => :east
  def self.kd_tree(points, tags: nil, distance: :euclidean)
    KDTree.new(points, tags: tags, distance: distance)
  end
end
