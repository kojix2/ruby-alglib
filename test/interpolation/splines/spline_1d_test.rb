# frozen_string_literal: true

require_relative '../../test_helper'

class SplineTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  X = [0, 1, 2, 3, 4, 5, 6, 7].freeze
  Y = X.map { |x| 2 * x + 1 }.freeze
  QUADRATIC = X.map { |x| x * x + 2 * x + 1 }.freeze

  def test_linear_akima_and_catmull_rom_builders
    %i[spline1dbuildlinear spline1dbuildakima spline1dbuildakimamod spline1dbuildcatmullrom].each do |method|
      spline = RAW.public_send(method, X, Y)
      assert_kind_of RAW::Spline1DInterpolant, spline
      assert_in_delta 4.0, spline.call(1.5), 1e-10, method.to_s
    end
    assert_raise(ArgumentError) { RAW.spline1dbuildlinear([0, 1], [1, 3, 99]) }
    spline = RAW.spline1dbuildlinear([0, 1, :unused], [1, 3], 2)
    assert_in_delta 2.0, RAW.spline1dcalc(spline, 0.5), 1e-10
  end

  def test_monotone_spline_remains_monotone_and_is_constant_outside_grid
    spline = RAW.spline1dbuildmonotone([0, 1, 2, 3], [2, 2.1, 6, 6.5])
    pairs = (0..30).map { |index| spline.call(index / 10.0) }.each_cons(2)
    pairs.each { |left, right| assert_operator left, :<=, right }
    assert_in_delta 2.0, spline.call(-0.5), 1e-10
    assert_in_delta 6.5, spline.call(3.5), 1e-10
  end

  def test_cubic_evaluation_derivatives_integral_and_unpack
    spline = RAW.spline1dbuildcubic(X, QUADRATIC)
    assert_vector [6.25, 5.0, 2.0], RAW.spline1ddiff(spline, 1.5)
    assert_in_delta 26.0 / 3, RAW.spline1dintegrate(spline, 2), 1e-10
    table = RAW.spline1dunpack(spline)
    assert_equal X.size - 1, table.size
    assert_vector [0, 1, 1, 2, 1, 0], table.first

    bounded = RAW.spline1dbuildcubic(X, QUADRATIC, nil, 1, 2.0, 1, 16.0)
    assert_vector [1.0, 2.0, 2.0], RAW.spline1ddiff(bounded, 0.0)
  end

  def test_natural_cubic_spline_and_derivatives_match_r
    x = [0, 0.5, 2, 3.5, 5]
    y = [1, -1, 2, 1.5, 4]
    points = [0.2, 1.1, 2.6, 4.5]
    reference = RReference.evaluate(<<~R, x: x, y: y, points: points)
      fit <- splinefun(x, y, method = "natural")
      lapply(points, function(point) c(fit(point), fit(point, deriv = 1), fit(point, deriv = 2)))
    R

    spline = RAW.spline1dbuildcubic(x, y, nil, 2, 0.0, 2, 0.0)
    assert_vectors reference, points.map { |point| RAW.spline1ddiff(spline, point) }
  end

  def test_grid_derivatives_and_resampling
    first = X.map { |x| 2 * x + 2 }
    second = Array.new(X.size, 2.0)
    assert_vector first, RAW.spline1dgriddiffcubic(X, QUADRATIC)
    assert_vectors [first, second], RAW.spline1dgriddiff2cubic(X, QUADRATIC)

    target = [2.5, 0.5, 1.5]
    values = target.map { |x| (x + 1)**2 }
    derivatives = target.map { |x| 2 * x + 2 }
    assert_vector values, RAW.spline1dconvcubic(X, QUADRATIC, target + [:unused], nil, 3)
    assert_vectors [values, derivatives], RAW.spline1dconvdiffcubic(X, QUADRATIC, target)
    assert_vectors [values, derivatives, [2, 2, 2]], RAW.spline1dconvdiff2cubic(X, QUADRATIC, target)
  end

  def test_hermite_and_reused_spline_buffers
    derivatives = X.map { |x| 2 * x + 2 }
    spline = RAW.spline1dbuildhermite(X, QUADRATIC, derivatives)
    assert_in_delta 9.0, spline.call(2), 1e-10

    buffer = RAW::Spline1DInterpolant.new
    assert_raise(RuntimeError) { buffer.call(2) }
    RAW.spline1dbuildlinearbuf(X, Y, buffer)
    assert_in_delta 5.0, buffer.call(2), 1e-10
    RAW.spline1dbuildhermitebuf(X, QUADRATIC, derivatives, buffer)
    assert_vector [6.25, 5.0, 2.0], RAW.spline1ddiff(buffer, 1.5)
  end

  def test_transforms_and_serialization
    spline = RAW.spline1dbuildlinear(X, Y)
    RAW.spline1dlintransx(spline, 2, 1)
    RAW.spline1dlintransy(spline, 3, -2)
    restored = RAW.spline1dunserialize(RAW.spline1dserialize(spline))
    assert_in_delta 19, spline.call(1), 1e-10
    assert_in_delta 19, restored.call(1), 1e-10
  end

  def test_smooth_and_legacy_fits_return_an_evaluable_model_and_report
    assert_fit RAW.spline1dfit(X, Y, 4, 0.01)
    %i[spline1dfitcubic spline1dfithermite spline1dfithermitedeprecated].each do |method|
      assert_fit RAW.public_send(method, X, Y, 4)
    end
  end

  def test_weighted_constrained_fits_respect_a_value_constraint
    weights = [1, 2, 1, 2, 1, 2, 1, 2]
    %i[spline1dfitcubicwc spline1dfithermitewc].each do |method|
      spline, report = RAW.public_send(method, X, Y, weights, [0], [1], [0], 4)
      assert_operator report.terminationtype, :>, 0
      assert_in_delta 1, spline.call(0), 1e-8
      assert_in_delta 8, spline.call(3.5), 1e-6
    end
    assert_raise(ArgumentError) { RAW.spline1dfitcubicwc(X, Y, weights, [0], [1], [], 4) }
  end

  def test_penalized_fits_return_the_legacy_status
    weighted = -> { RAW.spline1dfitpenalizedw(X, Y, Array.new(X.size, 1), 4, 0.0) }
    unweighted = -> { RAW.spline1dfitpenalized(X, Y, 4, 0.0) }
    [weighted, unweighted].each do |fit|
      info, spline, report = fit.call
      assert_operator info, :>, 0
      assert_kind_of RAW::Spline1DFitReport, report
      assert_in_delta 8, spline.call(3.5), 1e-6
    end
  end

  def test_ruby_spline_uses_natural_boundary_conditions_and_accepts_linear_models
    x = [0, 1, 3, 4].freeze
    y = [1, -1, 2, 4].freeze
    points = [0.5, 2.0, 3.5]
    model = Alglib.spline(x, y)
    assert_kind_of RAW::Spline1DInterpolant, model
    assert_in_delta 0, RAW.spline1ddiff(model, x.first).last, 1e-10
    reference = RReference.evaluate('splinefun(x, y, method = "natural")(points)', x: x, y: y, points: points)
    assert_vector reference, points.map { |point| model.call(point) }
    assert_in_delta 0, Alglib.spline(x, y, method: :linear).call(0.5), 1e-10
    assert_raise(ArgumentError) { Alglib.spline(x, y.take(2)) }
    assert_raise(ArgumentError) { Alglib.spline([0, 1, 1.0], [0, 1, 2]) }
    assert_raise(ArgumentError) { Alglib.spline([0.0, 1.0, 1e-16], [0, 1, 2]) }
    assert_raise(ArgumentError) { Alglib.spline(x, y, method: :unknown) }
  end

  def test_ruby_spline_signals_overflow_in_construction_and_evaluation
    limit = Float::MAX
    assert_raise(FloatDomainError) { Alglib.spline([0, 1], [limit, -limit]) }
    model = Alglib.spline([0, 1], [0, 2], method: :linear)
    assert_raise(FloatDomainError) { model.call(limit) }
  end

  private

  def assert_fit(result)
    spline, report = result
    assert_kind_of RAW::Spline1DFitReport, report
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 0, report.rmserror, 1e-6
    assert_in_delta 8, spline.call(3.5), 1e-6
  end

  def assert_vectors(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |left, right| assert_vector left, right }
  end

  def assert_vector(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |left, right| assert_in_delta left, right, 1e-9 }
  end
end
