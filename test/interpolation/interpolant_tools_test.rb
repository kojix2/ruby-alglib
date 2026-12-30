# frozen_string_literal: true

require_relative '../test_helper'

class InterpolantToolsTest < Test::Unit::TestCase
  def test_curve_storage_and_affine_transform
    x = [0, 1, 2]
    [Alglib.spline(x, x), Alglib.interpolate_polynomial(x, x)].each do |model|
      copy = Alglib.load_interpolant(Alglib.dump_interpolant(model))
      assert_same copy, Alglib.transform_interpolant!(copy, x: [2, 1], output: [3, -1])
      assert_in_delta 5, copy.call(0.5), DELTA
      assert_in_delta 0.5, model.call(0.5), DELTA
      assert_raise(ArgumentError) { Alglib.transform_interpolant!(copy, y: [2, 0]) }
    end
    assert_equal 2, Alglib.spline_coefficients(Alglib.spline(x, x)).size
    assert_equal [1, 1, 1], Alglib.spline_grid_derivatives(x, x)
    assert_equal [0, 0, 0], Alglib.spline_grid_derivatives(x, x, second: true).last
  end

  def test_surfaces_and_volumes
    axis = [0, 1]
    values = [[0, 1], [1, 2]]
    surface = Alglib.spline_2d(axis, axis, values)
    copy = Alglib.load_interpolant(Alglib.dump_interpolant(surface))
    Alglib.transform_interpolant!(copy, y: [1, 0.5], output: [2, 0])
    assert_in_delta 2, copy.call(0.5, 0), DELTA
    volume = Alglib.spline_3d(axis, axis, axis, [values, [[1, 2], [2, 3]]])
    Alglib.transform_interpolant!(volume, z: [2, 0], output: [1, 1])
    assert_in_delta 2, volume.call(0, 0, 0.5), DELTA
    [copy, volume].each { |model| assert_not_empty Alglib.spline_coefficients(model) }
  end

  def test_scattered_grid_and_serialization
    axis = [0, 1, 2]
    xy = axis.product(axis)
    rbf, = Alglib.fit_rbf(xy, xy.map(&:sum), tolerance: 1e-6, fast_tolerance: 1e-5)
    idw, = Alglib.interpolate_scattered(xy, xy.map(&:sum), method: :mstab, radius: 2, layers: 2, trend: :constant)
    assert_equal rbf.version, rbf.parameters.fetch(:version)
    assert_in_delta 2, rbf.fast_call([1, 1]), DELTA
    [rbf, idw].each do |model|
      copy = Alglib.load_interpolant(Alglib.dump_interpolant(model))
      assert_in_delta model.call([1, 1]), copy.call([1, 1]), DELTA
      grid = copy.grid([0, 1], [0, 1], mask: [true, false, true, true])
      assert_nil grid[0][1]
      assert_in_delta copy.call([1, 1]), grid[1][1], DELTA
      assert_raise(ArgumentError) { copy.grid(axis, axis, mask: [true]) }
    end
    model, = Alglib.fit_rbf(xy, xy.map(&:sum), method: :hierarchical, radius: 2, basis: :compact,
                             support: 0.1, max_iterations: 100)
    assert_in_delta 2, model.call([1, 1]), DELTA
    surface, = Alglib.fit_spline_2d(xy, xy.map(&:sum), grid: [3, 3], area: [0, 2, 0, 2], trend: :linear)
    assert_in_delta 2, surface.call(1, 1), DELTA
  end

  def test_fitting_options
    x = (0..10).to_a
    [nil, Array.new(x.size, 1)].each do |weights|
      fit, = Alglib.fit_spline(x, x, method: :penalized, basis: 4, weights: weights)
      assert_in_delta 4.5, fit.call(4.5), DELTA
    end
    center, radius = Alglib.fit_sphere([[1, 0], [0, 1], [-1, 0], [0, -1]], max_iterations: 20)
    assert_in_delta 0, center.first, DELTA
    assert_in_delta 1, radius, DELTA
    logistic, = Alglib.fit_logistic_curve(x, x.map { |v| 2.0 / (1 + v) }, restarts: 2, left: 2, right: 0)
    assert_equal 4, logistic.coefficients.size
    assert_in_delta 1, logistic.call(1), DELTA
  end
end
