# frozen_string_literal: true

require_relative '../../test_helper'

class RBFModelTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  FIELD = ->(x, y) { 2.0 + 3.0 * x - 4.0 * y }

  def test_algorithm_families_fit_an_affine_surface
    algorithms = {
      rbfsetalgoqnn: [1, []],
      rbfsetalgomultilayer: [1, [2.0, 4]],
      rbfsetalgohierarchical: [2, [2.0, 4, 0.0]],
      rbfsetalgothinplatespline: [3, []],
      rbfsetalgomultiquadricmanual: [3, [0.5]],
      rbfsetalgomultiquadricauto: [3, []],
      rbfsetalgobiharmonic: [3, []]
    }
    algorithms.each do |method, (expected_version, args)|
      model = RAW.rbfcreate(2)
      assert_kind_of RAW::RBFModel, model
      RAW.public_send(method, model, *args)
      RAW.rbfsetlinterm(model)
      if expected_version == 2
        RAW.rbfsetv2bf(model, 0)
        RAW.rbfsetv2its(model, 100)
        RAW.rbfsetv2supportr(model, 0.1)
      elsif expected_version == 3
        RAW.rbfsetv3tol(model, 1e-6)
        RAW.rbfsetfastevaltol(model, 1e-7)
      end
      RAW.rbfsetpoints(model, plane_points.map { |p| p + [nil] } + [nil], plane_points.length)
      report = RAW.rbfbuildmodel(model)
      assert_kind_of RAW::RBFReport, report
      assert_equal 1, report.terminationtype, method
      assert_equal expected_version, RAW.rbfgetmodelversion(model)
      assert_in_delta FIELD.call(0.35, 0.7), model.call([0.35, 0.7]).first, 1e-5, method
      assert_in_delta FIELD.call(0.4, 0.5), RAW.rbfcalc(model, [0.4, 0.5]).first, 1e-5, method
      assert_kind_of Integer, report.arows
      assert_kind_of Integer, report.acols
      assert_kind_of Integer, report.annz
      assert_kind_of Integer, report.iterationscount
      assert_kind_of Integer, report.nmv
      assert_kind_of Float, report.rmserror
      assert_kind_of Float, report.maxerror
    end
  end

  def test_scaled_vector_model_round_trips_through_the_alglib_text_format
    model = RAW.rbfcreate(2, 2)
    RAW.rbfsetalgothinplatespline(model)
    points = plane_points.map { |x, y, value| [x, y, value, 1.0 + x + y] }
    RAW.rbfsetpointsandscales(model, points, [2.0, 0.75])
    assert_equal 1, RAW.rbfbuildmodel(model).terminationtype
    nx, ny, _weights, centers, polynomial, version = RAW.rbfunpack(model)
    assert_equal [2, 2, 3], [nx, ny, version]
    assert_operator centers, :>, 0
    assert_equal [3, 3], polynomial.map(&:length)

    result = model.call([0.25, 0.3])
    assert_in_delta FIELD.call(0.25, 0.3), result[0], 1e-6
    assert_in_delta 1.55, result[1], 1e-6
    replacement = RAW.rbfunserialize(RAW.rbfserialize(model))
    result.zip(replacement.call([0.25, 0.3])).each do |expected, actual|
      assert_in_delta expected, actual, 1e-12
    end
    assert_raise(RuntimeError) { RAW.rbfunserialize('invalid') }
  end

  def test_failed_rebuild_preserves_the_previously_fitted_model
    model = RAW.rbfcreate(1)
    points = [[0, 2.0], [0.5, 2.0], [1, 2.0]]
    RAW.rbfsetconstterm(model)
    RAW.rbfsetpoints(model, points)
    assert_equal 1, RAW.rbfbuildmodel(model).terminationtype
    baseline = model.call([0.3])
    assert_in_delta 2.0, baseline.first, 1e-6

    RAW.rbfsetalgoqnn(model)
    RAW.rbfsetzeroterm(model)
    assert_equal(-3, RAW.rbfbuildmodel(model).terminationtype)
    assert_equal baseline, model.call([0.3])
    assert_equal 3, RAW.rbfgetmodelversion(model)
  end

  def test_a_ruby_thread_can_cancel_hierarchical_construction
    model = RAW.rbfcreate(2)
    RAW.rbfsetalgothinplatespline(model)
    RAW.rbfsetpoints(model, [[0, 0, 2], [0, 1, 3], [1, 0, 3], [1, 1, 4]])
    assert_equal 1, RAW.rbfbuildmodel(model).terminationtype
    point = [0.3, 0.4]
    previous = model.call(point)
    buffer = RAW.rbfcreatecalcbuffer(model)

    RAW.rbfsetalgohierarchical(model, 0.35, 7, 0.0)
    points = Array.new(60) do |i|
      Array.new(60) do |j|
        x = i / 59.0
        y = j / 59.0
        [x, y, Math.sin(4 * x) * Math.cos(3 * y)]
      end
    end.flatten(1)
    RAW.rbfsetpoints(model, points)
    RAW.rbfrequesttermination(model)
    worker = Thread.new { RAW.rbfbuildmodel(model) }
    cancelled = false
    while worker.alive?
      fraction = RAW.rbfpeekprogress(model)
      if fraction.positive? && fraction < 1.0
        RAW.rbfrequesttermination(model)
        cancelled = true
        break
      end
      sleep 0.001
    end
    report = worker.value
    assert cancelled
    assert_equal 8, report.terminationtype
    assert_equal 1.0, RAW.rbfpeekprogress(model)
    assert_equal previous, model.call(point)
    assert_equal previous, RAW.rbftscalcbuf(model, buffer, point, [])
  ensure
    worker&.join
  end

  private

  def plane_points
    Array.new(6) do |i|
      Array.new(7) do |j|
        x = i / 5.0
        y = j / 6.0
        [x, y, FIELD.call(x, y)]
      end
    end.flatten(1)
  end
end
