# frozen_string_literal: true

require_relative '../test_helper'

class InverseDistanceWeightingTest < Test::Unit::TestCase
  def test_ruby_interpolation_retains_the_report_when_fitting_overflows
    limit = Float::MAX
    model, report = Alglib.interpolate_scattered([[0], [1], [2]], [limit, limit, -limit])
    assert_nil model
    assert_false report.success?
  end

  RAW = Alglib::Raw

  def test_scalar_evaluators_and_the_textbook_shepard_midpoint
    one = RAW.idwbuildercreate(1)
    RAW.idwbuildersetalgotextbookshepard(one, 2.0)
    RAW.idwbuildersetpoints(one, [[0, 0], [2, 8]])
    one_model, report = RAW.idwfit(one)
    assert_kind_of RAW::IDWBuilder, one
    assert_kind_of RAW::IDWModel, one_model
    assert_kind_of RAW::IDWReport, report
    assert_in_delta 4.0, RAW.idwcalc1(one_model, 1.0), 1e-12
    assert_in_delta 8.0, RAW.idwcalc(one_model, [2.0]).first, 1e-10
    assert_in_delta 0.0, report.rmserror, 1e-10
    assert_in_delta 0.0, report.avgerror, 1e-10
    assert_in_delta 0.0, report.maxerror, 1e-10
    assert_in_delta 1.0, report.r2, 1e-10

    two = RAW.idwbuildercreate(2)
    RAW.idwbuildersetalgomstab(two, 4.0)
    RAW.idwbuildersetnlayers(two, 8)
    RAW.idwbuildersetpoints(two, [[0, 0, 2], [1, 0, 4], [1, 1, 7], [0, 1, 5]])
    two_model, = RAW.idwfit(two)
    assert_in_delta 7.0, RAW.idwcalc2(two_model, 1.0, 1.0), 1e-6

    three = RAW.idwbuildercreate(3)
    RAW.idwbuildersetalgotextbookmodshepard(three, 0.8)
    RAW.idwbuildersetuserterm(three, 6.0)
    RAW.idwbuildersetpoints(three, [[0, 0, 0, 1], [1, 1, 1, 4]])
    three_model, = RAW.idwfit(three)
    assert_in_delta 1.0, RAW.idwcalc3(three_model, 0, 0, 0), 1e-10
    assert_in_delta 6.0, RAW.idwcalc3(three_model, 9, 9, 9), 1e-10
    assert_raise(ArgumentError) { RAW.idwcalc2(three_model, 0, 0) }
  end

  def test_vector_models_preserve_buffer_identity_and_round_trip
    builder = RAW.idwbuildercreate(2, 2)
    points = [[0, 0, 1, 2], [1, 0, 3, 7], [0, 2, 5, 11], [1, 2, 9, 13]]
    RAW.idwbuildersetconstterm(builder)
    RAW.idwbuildersetpoints(builder, points.map { |row| row + [nil] } + [nil], 4)
    model, report = RAW.idwfit(builder)
    assert_operator report.r2, :>, 0.999999

    buffer = RAW.idwcreatecalcbuffer(model)
    output = [nil, nil, :tail]
    assert_kind_of RAW::IDWCalcBuffer, buffer
    assert_same output, RAW.idwcalcbuf(model, [1, 2, nil], output)
    assert_vector [9, 13], output.take(2)
    assert_equal :tail, output.last
    assert_same output, RAW.idwtscalcbuf(model, buffer, [0, 0], output)
    assert_vector [1, 2], output.take(2)
    assert_equal :tail, output.last
    assert_vector [5, 11], model.call([0, 2])

    decoded = RAW.idwunserialize(RAW.idwserialize(model))
    assert_vector model.call([0.35, 1.25]), decoded.call([0.35, 1.25])
    assert_raise(ArgumentError) { RAW.idwtscalcbuf(decoded, buffer, [0, 0], output) }
    assert_raise(ArgumentError) { RAW.idwcalc2(model, 0, 0) }
  end

  def test_grid_evaluation_selects_masked_points_and_flattens_components
    builder = RAW.idwbuildercreate(2, 2)
    RAW.idwbuildersetalgotextbookshepard(builder, 2.0)
    RAW.idwbuildersetpoints(builder, [[0, 1, 2, 3], [2, 1, 4, 5], [0, 4, 6, 7], [2, 4, 8, 9]])
    model, = RAW.idwfit(builder)
    result = RAW.idwgridcalc2v(model, [0, 2, nil], [1, 4], 2)
    assert_vector [2, 3, 4, 5, 6, 7, 8, 9], result
    subset = RAW.idwgridcalc2vsubset(model, [0, 2], [1, 4], [false, true, true, false])
    assert_equal result.size, subset.size
    assert_vector [4, 5, 6, 7], subset[2, 4]
    assert_raise(ArgumentError) { RAW.idwgridcalc2vsubset(model, [0, 2], [1, 4], [true]) }
    assert_raise(RuntimeError) { RAW.idwgridcalc2v(model, [2, 0], [1, 4]) }
  end

  def test_prior_can_change_between_fits_and_empty_data_is_supported
    builder = RAW.idwbuildercreate(1)
    RAW.idwbuildersetalgotextbookmodshepard(builder, 0.5)
    RAW.idwbuildersetpoints(builder, [[0, 2], [1, 4]])
    RAW.idwbuildersetzeroterm(builder)
    zero, = RAW.idwfit(builder)
    RAW.idwbuildersetconstterm(builder)
    mean, = RAW.idwfit(builder)
    assert_in_delta 0.0, RAW.idwcalc1(zero, 10), 1e-12
    assert_in_delta 3.0, RAW.idwcalc1(mean, 10), 1e-12
    RAW.idwbuildersetpoints(builder, [])
    empty, = RAW.idwfit(builder)
    assert_equal [0.0], empty.call([3])
  end

  def test_progress_can_be_read_during_fitting_from_another_ruby_thread
    builder = RAW.idwbuildercreate(2)
    RAW.idwbuildersetalgomstab(builder, 0.5)
    RAW.idwbuildersetnlayers(builder, 9)
    points = Array.new(60) do |i|
      Array.new(60) do |j|
        x = i / 59.0
        y = j / 59.0
        [x, y, Math.sin(4.0 * x) * Math.cos(3.0 * y)]
      end
    end.flatten(1)
    RAW.idwbuildersetpoints(builder, points)
    assert_equal 0.0, RAW.idwpeekprogress(builder)

    progress = []
    thread = nil
    coordinate = Class.new(Numeric) do
      define_method(:to_f) do
        thread = Thread.new { RAW.idwfit(builder) }
        deadline = Process.clock_gettime(Process::CLOCK_MONOTONIC) + 5
        while thread.alive? && Process.clock_gettime(Process::CLOCK_MONOTONIC) < deadline
          fraction = RAW.idwpeekprogress(builder)
          progress << fraction
          break if fraction.positive? && fraction < 1.0

          Thread.pass
        end
        0.0
      end
    end.new
    assert_raise(RuntimeError) { RAW.idwbuildersetpoints(builder, [[coordinate, 0, 0]]) }
    while thread.alive?
      fraction = RAW.idwpeekprogress(builder)
      progress << fraction
      sleep 0.001
    end
    model, = thread.value
    assert progress.any? { |value| value > 0.0 && value < 1.0 }
    assert_equal progress.sort, progress
    assert_equal 1.0, RAW.idwpeekprogress(builder)
    assert_in_delta points[305][2], model.call(points[305].take(2)).first, 1e-6
  ensure
    thread&.join
  end

  def test_ruby_scattered_interpolant_accepts_coordinates_and_values
    points = [[0].freeze, [2].freeze].freeze
    values = [0, 8].freeze
    model, report = Alglib.interpolate_scattered(points, values)
    assert_in_delta 4, model.call([1]), 1e-10
    assert_raise(ArgumentError) { model.call([1, 2]) }
    assert_in_delta 0, report.rmserror, 1e-10
    assert_raise(ArgumentError) { Alglib.interpolate_scattered(points, [0]) }
  end

  private

  def assert_vector(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |value, result| assert_in_delta value, result, 1e-6 }
  end
end
