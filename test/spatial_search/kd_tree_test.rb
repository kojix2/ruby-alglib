# frozen_string_literal: true

require_relative '../test_helper'

class KDTreeTest < Test::Unit::TestCase
  def test_ruby_box_and_approximate_search
    tree = Alglib.kd_tree([[0, 0], [1, 1], [3, 4]], tags: %i[a b c])
    assert_equal :b, tree.nearest([0, 0], epsilon: 0.1, self_match: false).first.tag
    assert_equal [:b], tree.within_radius([0, 0], radius: 3, sorted: false, self_match: false).map(&:tag)
    neighbors = tree.within_box([0, 0], [1, 1])
    assert_equal %i[a b], neighbors.map(&:tag).sort
    assert_nil neighbors.first.distance
    assert_empty tree.within_box([10, 10], [20, 20])
    assert_raise(ArgumentError) { tree.within_box([2, 1], [1, 1]) }
  end

  def test_ruby_tree_signals_nonfinite_distances
    tree = Alglib.kd_tree([[0, 0], [1, 1]])
    assert_raise(FloatDomainError) { tree.nearest([Float::MAX, Float::MAX]) }
  end

  RAW = Alglib::Raw
  POINTS = [[0, 0, 10], [2, 0, 20], [1, 1, 30], [5, 0, 40]].freeze
  TAGS = [100, -20, 300, 400].freeze

  def setup
    @tree = RAW.kdtreebuildtagged(POINTS, TAGS, 2, 1, 2)
  end

  def test_nearest_neighbors_return_coordinates_payloads_tags_and_distances
    assert_kind_of RAW::KDTree, @tree
    assert_equal 2, RAW.kdtreequeryknn(@tree, [0, 0], 2)
    assert_equal [[0.0, 0.0], [1.0, 1.0]], RAW.kdtreequeryresultsx(@tree)
    assert_equal [POINTS[0], POINTS[2]], RAW.kdtreequeryresultsxy(@tree)
    assert_equal [100, 300], RAW.kdtreequeryresultstags(@tree)
    assert_in_delta 0.0, RAW.kdtreequeryresultsdistances(@tree)[0], 1e-12
    assert_in_delta Math.sqrt(2), RAW.kdtreequeryresultsdistances(@tree)[1], 1e-12
    reference = RReference.evaluate(<<~R, points: POINTS, tags: TAGS, query: [0, 0])
      distances <- sqrt(rowSums(sweep(points[, 1:2], 2, query)^2))
      nearest <- head(order(distances), 2)
      list(tags = tags[nearest], distances = distances[nearest])
    R
    assert_equal reference.fetch('tags'), RAW.kdtreequeryresultstags(@tree)
    reference.fetch('distances').zip(RAW.kdtreequeryresultsdistances(@tree)).each do |expected, actual|
      assert_in_delta expected, actual, 1e-12
    end

    assert_equal 2, RAW.kdtreequeryaknn(@tree, [0, 0], 2, 0.0, false)
    assert_equal [[1.0, 1.0], [2.0, 0.0]], RAW.kdtreequeryresultsxi(@tree)
    assert_equal [POINTS[2], POINTS[1]], RAW.kdtreequeryresultsxyi(@tree)
    assert_equal [300, -20], RAW.kdtreequeryresultstagsi(@tree)
    assert_in_delta Math.sqrt(2), RAW.kdtreequeryresultsdistancesi(@tree)[0], 1e-12
    assert_in_delta 2.0, RAW.kdtreequeryresultsdistancesi(@tree)[1], 1e-12
  end

  def test_ruby_tree_returns_tagged_neighbors_with_distances
    index = Alglib.kd_tree(POINTS.map { |row| row.take(2) }, tags: %i[a b c d])
    neighbors = index.nearest([0, 0], count: 2)
    assert_equal %i[a c], neighbors.map(&:tag)
    assert_equal [[0, 0], [1, 1]], neighbors.map(&:point)
    assert_in_delta Math.sqrt(2), neighbors.last.distance, 1e-12
    assert_equal %i[a c], index.within_radius([0, 0], radius: 1.5).map(&:tag)
    assert_empty index.within_radius([3, 3], radius: 0.5)
    assert_raise(ArgumentError) { index.nearest([0, 0, 1]) }
    assert_raise(ArgumentError) { index.nearest([0, 0], count: 0) }
  end

  def test_radius_and_box_queries
    assert_equal 2, RAW.kdtreequeryrnn(@tree, [0, 0], 1.5)
    assert_equal [100, 300], RAW.kdtreequeryresultstags(@tree)
    assert_equal 2, RAW.kdtreequeryrnnu(@tree, [0, 0], 2.1, false)
    assert_equal [-20, 300], RAW.kdtreequeryresultstags(@tree).sort
    assert_equal 2, RAW.kdtreequerybox(@tree, [0, 0], [2, 0])
    assert_equal [-20, 100], RAW.kdtreequeryresultstags(@tree).sort
    assert_equal 0, RAW.kdtreequerybox(@tree, [9, 9], [10, 10])
    assert_equal [], RAW.kdtreequeryresultsx(@tree)
  end

  def test_separate_request_buffers_hold_independent_results
    first = RAW.kdtreecreaterequestbuffer(@tree)
    second = RAW.kdtreecreaterequestbuffer(@tree)
    assert_kind_of RAW::KDTreeRequestBuffer, first
    assert_equal 1, RAW.kdtreetsqueryknn(@tree, first, [5, 0], 1)
    assert_equal 2, RAW.kdtreetsqueryaknn(@tree, second, [0, 0], 2, 0.0)
    assert_equal 1, RAW.kdtreequeryknn(@tree, [2, 0], 1)

    assert_equal [400], RAW.kdtreetsqueryresultstags(@tree, first)
    assert_equal [[5.0, 0.0]], RAW.kdtreetsqueryresultsx(@tree, first)
    assert_equal [POINTS[3]], RAW.kdtreetsqueryresultsxy(@tree, first)
    assert_equal [0.0], RAW.kdtreetsqueryresultsdistances(@tree, first)
    assert_equal [100, 300], RAW.kdtreetsqueryresultstags(@tree, second)
    assert_equal [-20], RAW.kdtreequeryresultstags(@tree)

    assert_equal 1, RAW.kdtreetsqueryrnn(@tree, first, [0, 0], 1.5, false)
    assert_equal [300], RAW.kdtreetsqueryresultstags(@tree, first)
    assert_equal 3, RAW.kdtreetsqueryrnnu(@tree, first, [0, 0], 2.1)
    assert_equal [-20, 100, 300], RAW.kdtreetsqueryresultstags(@tree, first).sort
    assert_equal 1, RAW.kdtreetsquerybox(@tree, first, [1, 1], [1, 1])
    assert_equal [300], RAW.kdtreetsqueryresultstags(@tree, first)

    other_tree = RAW.kdtreebuildtagged(POINTS, TAGS, 2, 1, 2)
    assert_raise(ArgumentError) { RAW.kdtreetsqueryknn(other_tree, first, [0, 0], 1) }
    assert_raise(ArgumentError) { RAW.kdtreetsqueryresultsx(other_tree, first) }
  end

  def test_output_arrays_replace_only_the_prefix_when_they_fit
    RAW.kdtreequeryknn(@tree, [1, 1], 1)
    tags = [:old, :tail]
    coordinates = [[:old, :old, :tail], [:unused, :row]]
    assert_same tags, RAW.kdtreequeryresultstags(@tree, tags)
    assert_same coordinates, RAW.kdtreequeryresultsx(@tree, coordinates)
    assert_equal [300, :tail], tags
    assert_equal [[1.0, 1.0, :tail], [:unused, :row]], coordinates
    assert_raise(FrozenError) { RAW.kdtreequeryresultstags(@tree, [].freeze) }

    small = [[-1]]
    assert_same small, RAW.kdtreequeryresultsxy(@tree, small)
    assert_equal [POINTS[2]], small

    buffer = RAW.kdtreecreaterequestbuffer(@tree)
    RAW.kdtreetsqueryknn(@tree, buffer, [0, 0], 2)
    distances = [:old, :old, :tail]
    assert_same distances, RAW.kdtreetsqueryresultsdistances(@tree, buffer, distances)
    assert_equal 0.0, distances[0]
    assert_in_delta Math.sqrt(2), distances[1], 1e-12
    assert_equal :tail, distances[2]

    RAW.kdtreequerybox(@tree, [9, 9], [10, 10])
    assert_same tags, RAW.kdtreequeryresultstags(@tree, tags)
    assert_equal [300, :tail], tags
  end

  def test_tree_serialization_round_trip_and_empty_trees
    tree = RAW.kdtreeunserialize(RAW.kdtreeserialize(@tree))
    assert_equal 1, RAW.kdtreequeryknn(tree, [2, 0], 1)
    assert_equal [POINTS[1]], RAW.kdtreequeryresultsxy(tree)
    assert_equal [-20], RAW.kdtreequeryresultstags(tree)
    assert_raise(RuntimeError) { RAW.kdtreeunserialize('invalid tree') }

    empty = RAW.kdtreeunserialize(RAW.kdtreeserialize(RAW.kdtreebuild([], 2, 0, 2)))
    assert_equal 0, RAW.kdtreequeryknn(empty, [0, 0], 1)
    assert_equal [], RAW.kdtreequeryresultsdistancesi(empty)
  end

  def test_point_count_tags_and_distance_norms
    tree = RAW.kdtreebuild(POINTS, 2, 0, 1, 1)
    assert_equal 1, RAW.kdtreequeryknn(tree, [1, 1], 3)
    assert_equal [0], RAW.kdtreequeryresultstags(tree)
    assert_equal [2.0], RAW.kdtreequeryresultsdistances(tree)

    tree = RAW.kdtreebuildtagged(POINTS, [123, :unused], 2, 1, 0, 1)
    assert_equal 1, RAW.kdtreequeryknn(tree, [1, 1], 3)
    assert_equal [123], RAW.kdtreequeryresultstags(tree)
    assert_equal [1.0], RAW.kdtreequeryresultsdistances(tree)

    assert_raise(ArgumentError) { RAW.kdtreebuildtagged(POINTS, [123], 2, 1, 2) }
    assert_raise(ArgumentError) { RAW.kdtreebuild(POINTS, 2, 1, 2, 5) }
    assert_raise(ArgumentError) { RAW.kdtreebuild(POINTS, 0, 1, 2) }
    assert_raise(RuntimeError) { RAW.kdtreequeryknn(tree, [1], 3) }
  end
end
