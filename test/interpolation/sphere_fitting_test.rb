# frozen_string_literal: true

require_relative '../test_helper'

class SphereFittingTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_exact_circle_has_the_same_radius_for_each_fitting_criterion
    center = [3.0, -4.0]
    points = circle(center, 2.5)
    %i[fitspherels fitspheremc fitspheremi nsfitspheremcc nsfitspheremic].each do |method|
      origin, radius = RAW.public_send(method, points)
      assert_coordinates center, origin
      assert_in_delta 2.5, radius, 1e-7, method
    end
    %i[fitspheremz nsfitspheremzc].each do |method|
      origin, inner, outer = RAW.public_send(method, points)
      assert_coordinates center, origin
      assert_in_delta 2.5, inner, 1e-7, method
      assert_in_delta 2.5, outer, 1e-7, method
    end
  end

  def test_extended_options_and_prefix_dimensions
    center = [1.0, -2.0]
    points = circle(center, 3.0).map { |point| point + [nil] } + [nil]
    [[0, 3.0, 3.0], [1, 0.0, 3.0], [2, 3.0, 0.0], [3, 3.0, 3.0]].each do |type, inner, outer|
      origin, fitted_inner, fitted_outer = RAW.fitspherex(points, type, 1e-10, 20, points.size - 1, 2)
      assert_coordinates center, origin
      assert_in_delta inner, fitted_inner, 1e-7
      assert_in_delta outer, fitted_outer, 1e-7
    end

    result = RAW.fitspherex(circle(center, 3.0), 3)
    assert_equal result, RAW.nsfitspherex(circle(center, 3.0), 3, 0.0, 0, 10.0)
  end

  def test_least_squares_works_in_more_than_two_dimensions
    center = [10, -4, 3, 6]
    points = center.each_index.flat_map do |axis|
      [-2, 2].map do |shift|
        center.each_index.map { |index| index == axis ? center[index] + shift : center[index] }
      end
    end
    origin, radius = RAW.fitspherels(points)
    assert_coordinates center, origin
    assert_in_delta 2.0, radius, 1e-8
    assert_raise(ArgumentError) { RAW.fitspherels([]) }
    assert_raise(ArgumentError) { RAW.fitspherels([[1, 2], [3]]) }
  end

  private

  def circle(center, radius)
    Array.new(12) do |i|
      theta = i * Math::PI / 6
      [center[0] + radius * Math.cos(theta), center[1] + radius * Math.sin(theta)]
    end
  end

  def assert_coordinates(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |value, coordinate| assert_in_delta value, coordinate, 1e-7 }
  end
end
