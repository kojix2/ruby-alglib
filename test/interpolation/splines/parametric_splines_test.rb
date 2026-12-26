# frozen_string_literal: true

require_relative '../../test_helper'

class ParametricSplinesTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_planar_spline_evaluates_and_differentiates_a_quadratic_curve
    model = RAW.pspline2build([[0, 0], [0.5, 0.25], [1, 1], nil], 2, 0, 3)
    assert_kind_of RAW::PSpline2Interpolant, model
    assert_equal [0.0, 0.5, 1.0], RAW.pspline2parametervalues(model)
    assert_coordinates [0.25, 0.0625], RAW.pspline2calc(model, 0.25)
    assert_coordinates [0.25, 0.0625], model.call(0.25)

    point, first = RAW.pspline2diff(model, 0.5)
    assert_coordinates [0.5, 0.25], point
    assert_coordinates [1.0, 1.0], first
    point, first, second = RAW.pspline2diff2(model, 0.5)
    assert_coordinates [0.5, 0.25], point
    assert_coordinates [1.0, 1.0], first
    assert_coordinates [0.0, 2.0], second
    unit = 1.0 / Math.sqrt(2.0)
    assert_coordinates [unit, unit], RAW.pspline2tangent(model, 0.5)
    analytic_length = 0.5 * Math.sqrt(5) + 0.25 * Math.asinh(2)
    assert_in_delta analytic_length, RAW.pspline2arclength(model, 0.0, 1.0), 1e-10
    assert_in_delta(-analytic_length, RAW.pspline2arclength(model, 1.0, 0.0), 1e-10)
  end

  def test_spatial_spline_returns_coordinate_vectors
    model = RAW.pspline3build([[0, 0, 0], [0.5, 1, 1], [1, 2, 2]], 1, 1)
    assert_kind_of RAW::PSpline3Interpolant, model
    assert_equal [0.0, 0.5, 1.0], RAW.pspline3parametervalues(model)
    assert_coordinates [0.25, 0.5, 0.5], RAW.pspline3calc(model, 0.25)
    assert_coordinates [0.25, 0.5, 0.5], model.call(0.25)

    point, first = RAW.pspline3diff(model, 0.25)
    assert_coordinates [0.25, 0.5, 0.5], point
    assert_coordinates [1.0, 2.0, 2.0], first
    point, first, second = RAW.pspline3diff2(model, 0.25)
    assert_coordinates [0.25, 0.5, 0.5], point
    assert_coordinates [1.0, 2.0, 2.0], first
    assert_coordinates [0.0, 0.0, 0.0], second
    assert_coordinates [1.0 / 3, 2.0 / 3, 2.0 / 3], RAW.pspline3tangent(model, 0.25)
    assert_in_delta 3.0, RAW.pspline3arclength(model, 0.0, 1.0), 1e-10
  end

  def test_periodic_splines_revisit_each_knot_and_wrap_the_parameter
    planar = [[1, 0], [0, 1], [-1, 0], [0, -1]]
    spatial = [[1, 0, 0], [0, 1, 1], [-1, 0, 0], [0, -1, -1]]
    { 2 => planar, 3 => spatial }.each do |dimension, points|
      model = RAW.public_send("pspline#{dimension}buildperiodic", points, 2, 2)
      values = RAW.public_send("pspline#{dimension}parametervalues", model)
      assert_equal points.size, values.size
      assert_operator values.last, :<, 1.0
      points.zip(values).each do |point, t|
        assert_coordinates point, model.call(t)
        assert_coordinates point, model.call(t + 2)
        assert_coordinates point, model.call(t - 3)
      end
      assert_coordinates model.call(0.0), model.call(1.0)
    end
  end

  def test_invalid_shape_and_consecutive_knots_raise
    assert_raise(ArgumentError) { RAW.pspline3build([[0, 0], [1, 1]], 1, 0) }
    assert_raise(ArgumentError) { RAW.pspline2build([[0, 0], [0, 0]], 1, 0) }
    assert_raise(ArgumentError) { RAW.pspline2buildperiodic([[0, 0], [1, 0], [0, 0]], 2, 0) }
    assert_raise(ArgumentError) { RAW.pspline2build([[0, 0], [1, Float::INFINITY]], 2, 0) }
  end

  private

  def assert_coordinates(expected, actual)
    assert_equal expected.length, actual.length
    expected.zip(actual).each { |value, result| assert_in_delta value, result, 1e-10 }
  end
end
