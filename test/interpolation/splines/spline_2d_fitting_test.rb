# frozen_string_literal: true

require_relative '../../test_helper'

class Spline2DFittingTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  FIRST = ->(x, y) { 7.0 + 2.0 * x - 3.0 * y }
  SECOND = ->(x, y) { 1.0 - x + 4.0 * y }

  def test_builders_fit_a_vector_valued_surface_with_each_solver
    points = Array.new(8) do |i|
      Array.new(9) do |j|
        x = i / 7.0
        y = j / 8.0
        [x, y, FIRST.call(x, y), SECOND.call(x, y)]
      end
    end.flatten(1)
    solvers = {
      spline2dbuildersetalgoblocklls: [0.0],
      spline2dbuildersetalgonaivells: [0.0],
      spline2dbuildersetalgofastddm: [1, 0.0]
    }
    solvers.each do |method, arguments|
      builder = RAW.spline2dbuildercreate(2)
      assert_kind_of RAW::Spline2DBuilder, builder
      RAW.spline2dbuildersetlinterm(builder)
      RAW.spline2dbuildersetpoints(builder, points + [nil], points.length)
      RAW.spline2dbuildersetgrid(builder, 4, 4)
      RAW.public_send(method, builder, *arguments)
      spline, report = RAW.spline2dfit(builder)
      assert_kind_of RAW::Spline2DInterpolant, spline
      assert_kind_of RAW::Spline2DFitReport, report
      assert_in_delta FIRST.call(0.3, 0.65), spline.call(0.3, 0.65)[0], 1e-8
      assert_in_delta SECOND.call(0.3, 0.65), spline.call(0.3, 0.65)[1], 1e-8
      assert_in_delta 0.0, report.rmserror, 1e-9
      assert_in_delta 0.0, report.avgerror, 1e-9
      assert_in_delta 0.0, report.maxerror, 1e-9
      assert_in_delta 1.0, report.r2, 1e-9
    end
  end

  def test_prior_terms_and_fitting_area_can_change_before_reuse
    builder = RAW.spline2dbuildercreate
    points = Array.new(5) do |i|
      Array.new(5) { |j| [i / 4.0, j / 4.0, 5.0] }
    end.flatten(1)
    RAW.spline2dbuildersetpoints(builder, points)
    RAW.spline2dbuildersetarea(builder, -0.2, 1.2, -0.2, 1.2)
    RAW.spline2dbuildersetgrid(builder, 4, 4)
    RAW.spline2dbuildersetuserterm(builder, 5)
    initial, = RAW.spline2dfit(builder)
    assert_in_delta 5.0, initial.call(0.3, 0.6), 1e-10

    RAW.spline2dbuildersetareaauto(builder)
    RAW.spline2dbuildersetconstterm(builder)
    constant, = RAW.spline2dfit(builder)
    assert_in_delta 5.0, constant.call(0.3, 0.6), 1e-10

    RAW.spline2dbuildersetzeroterm(builder)
    RAW.spline2dbuildersetpoints(builder, points.map { |x, y, value| [x, y, value - 5.0] })
    zero, = RAW.spline2dfit(builder)
    assert_in_delta 0.0, zero.call(0.3, 0.6), 1e-10
    assert_in_delta 5.0, initial.call(0.3, 0.6), 1e-10
  end
end
