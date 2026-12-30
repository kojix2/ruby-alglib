# frozen_string_literal: true

require_relative '../test_helper'

class CurveModelsTest < Test::Unit::TestCase
  X = (0..7).to_a.freeze
  Y = X.map { |v| 1 + 2 * v }.freeze

  def test_resampling_and_surface_boundaries
    axis = [0, 1, 2]
    data = axis.map { |y| axis.map { |x| x + y } }
    dx = Array.new(3) { [1, 1, 1] }
    dxy = Array.new(3) { [0, 0, 0] }
    hermite = Alglib.hermite_surface(axis, axis, data, dx: dx, dy: dx, dxy: dxy)
    clamped = Alglib.clamped_surface(axis, axis, data, bottom: [1] * 3)
    [hermite, clamped].each do |model|
      assert_in_delta 1.2, model.call(0.5, 0.7), DELTA
      assert_in_delta 1, Alglib.spline_derivatives(model, 0.5, 0.7, component: 0)[1], DELTA
    end
    [0, 1, 2].each do |order|
      result = Alglib.resample_spline(X, Y, [0.5, 1.5], derivatives: order)
      assert_equal [2, 4], order.zero? ? result : result.first
    end
  end

  def test_grid_layout
    xy = [0, 1, 2].repeated_permutation(2).to_a
    xyz = [0, 1, 2].repeated_permutation(3).to_a
    idw, = Alglib.interpolate_scattered(xy, xy)
    rbf, = Alglib.fit_rbf(xy, xy)
    volume, = Alglib.fit_rbf(xyz, xyz.map(&:sum))
    [idw, rbf].each do |model|
      node = model.grid([0, 1, 2], [0, 1])[1][2]
      assert_in_delta 2, node[0], DELTA
      assert_in_delta 1, node[1], DELTA
    end
    assert_in_delta 4, volume.grid([0, 1, 2], [0, 1], [0, 1])[1][1][2], DELTA
  end

  def test_splines
    %i[akima modified_akima catmull_rom].each do |method|
      spline = Alglib.spline(X, Y, method: method)
      assert_in_delta 4, spline.call(1.5), DELTA
      assert_in_delta 6, Alglib.integrate_spline(spline, 0, 2), DELTA
    end
    model = Alglib.spline(X, Y, method: :hermite, derivatives: [2] * 8)
    assert_equal [4, 2, 0], Alglib.spline_derivatives(model, 1.5)
    assert_raise(ArgumentError) { Alglib.spline(X, Y, method: :hermite) }
    assert_raise(ArgumentError) { Alglib.spline(X, Y, derivatives: [2] * 8) }
  end

  def test_polynomial_and_rational
    models = [
      Alglib.interpolate_polynomial(X, Y),
      Alglib.interpolate_polynomial([0, 7], Y, grid: :uniform),
      Alglib.interpolate_rational(X, Y),
      Alglib.interpolate_rational([0, 1], [1, 3], weights: [1, -1]),
      Alglib.polynomial([1, 2]),
      Alglib.polynomial([1, 2], interval: [-1, 1])
    ]
    models.each do |model|
      assert_in_delta 2, model.call(0.5), DELTA
      assert_in_delta 2, Alglib.barycentric_derivatives(model, 0.5)[1], DELTA
    end
    assert_in_delta 2, Alglib.polynomial_coefficients(models[0])[1], DELTA
    assert_in_delta 2, Alglib.polynomial_coefficients(models[0], interval: [-1, 1])[1], DELTA
    assert_raise(ArgumentError) { Alglib.interpolate_polynomial([1, 2], [3]) }
  end

  def test_weighted_fits_and_constraints
    options = { weights: [1] * X.size, constraints: [[0, 1, 0]] }
    [{}, options].each do |args|
      [
        Alglib.fit_polynomial(X, Y, degree: 1, **args),
        Alglib.fit_rational(X, Y, basis: 4, **args),
        Alglib.fit_spline(X, Y, basis: 4, method: :cubic, **args),
        Alglib.fit_spline(X, Y, basis: 4, method: :hermite, **args),
        Alglib.fit_spline(X, Y, basis: 4, penalty: 0.01)
      ].each do |model, report|
        assert_not_nil report
        assert_in_delta 4, model.call(1.5), DELTA
      end
    end
    features = X.map { |v| [v, 1] }
    [nil, [1] * 8].product([nil, [[0, 1, 1]]]).each do |w, c|
      coefficients, = Alglib.fit_linear_least_squares(features, Y, weights: w, constraints: c)
      assert_in_delta 2, coefficients.first, DELTA
    end
    coeff, = Alglib.fit_nonlinear_least_squares(features, Y, initial: [0, 0], weights: [1] * 8,
                                                upper: [nil, 1], constraints: { matrix: [[1, 0]], lower: [1] }) do |p, x|
      p[0] * x[0] + p[1]
    end
    assert_in_delta 2, coeff.first, DELTA
    assert_raise(ArgumentError) { Alglib.fit_polynomial(X, Y, degree: 2, constraints: [[0, 1, 2]]) }
  end

  def test_spheres_and_logistic_curves
    points = Array.new(12) { |i| [Math.cos(i), Math.sin(i)] }
    %i[least_squares inscribed circumscribed minimum_zone].each do |method|
      center, radius = Alglib.fit_sphere(points, method: method)
      assert_in_delta 0, center[0], DELTA
      assert_in_delta 1, radius, DELTA
    end
    x = Array.new(35) { |i| 10.0**(-2.0 + i / 10.0) }
    y = x.map { |v| 2 + 6 / (1 + (v / 3)**2) }
    [4, 5].product([{}, { left: 8, right: 2 }]).each do |n, args|
      model, = Alglib.fit_logistic_curve(x, y, parameters: n, **args)
      assert_equal n, model.coefficients.size
      assert_in_delta 5, model.call(3), 1e-3
    end
  end

  def test_curves
    [[0, 0], [0, 0, 0]].each do |start|
      spline = Alglib.parametric_spline([start, [1, *start.drop(1)], [2, *start.drop(1)]])
      assert_in_delta 2, spline.arc_length, DELTA
      assert_in_delta 1, spline.call(0.5).first, DELTA
      assert_equal [0, 0.5, 1], spline.parameters
      assert_in_delta 1, spline.tangent(0.2).first, DELTA
      assert_in_delta 2, spline.derivatives(0.2)[1].first, DELTA
    end
    assert_equal [0, 2], Alglib.simplify_curve([[0, 0], [1, 1], [2, 2]], sections: 1)[1]
    assert_equal [0, 7], Alglib.simplify_graph(X, Y, sections: 1).first
    assert_equal [0, 7], Alglib.simplify_graph(X, Y, tolerance: 0.01).first
  end

  def test_grids
    axis = [0, 1]
    grid = [[1, 2], [3, 4]]
    %i[bilinear bicubic].each do |method|
      model = Alglib.spline_2d(axis, axis, grid, method: method)
      assert_in_delta 2.5, model.call(0.5, 0.5), DELTA
      assert_in_delta 2.5, Alglib.resample_grid(grid, height: 3, width: 3, method: method)[1][1], DELTA
      missing = Alglib.spline_2d(axis, axis, [[1, nil], [3, 4]], method: method)
      assert_predicate missing.call(0.5, 0.5), :nan?
    end
    model = Alglib.spline_2d(axis, axis, grid)
    assert_in_delta 1, Alglib.spline_derivatives(model, 0.5, 0.5)[1], DELTA
    volume = [grid, [[5, 6], [7, 8]]]
    assert_in_delta 4.5, Alglib.spline_3d(axis, axis, axis, volume).call(0.5, 0.5, 0.5), DELTA
    assert_in_delta 4.5, Alglib.resample_volume(volume, depth: 3, height: 3, width: 3)[1][1][1], DELTA
    assert_raise(ArgumentError) { Alglib.spline_2d(axis, axis, [[1, 2], [3]]) }
  end

  def test_scattered_samples
    points = (0..5).to_a.product((0..5).to_a)
    values = points.map { |x, y| 7 + 2 * x - 3 * y }
    %i[block fast naive].each do |method|
      model, = Alglib.fit_spline_2d(points, values, grid: [4, 4], method: method)
      assert_in_delta 6, model.call(1, 1), DELTA
    end
    %i[thin_plate multiquadric biharmonic hierarchical multilayer qnn].each do |method|
      model, = Alglib.fit_rbf(points, values, method: method, radius: 2.0)
      assert_in_delta 6, model.call([1, 1]), DELTA
    end
    vector, = Alglib.fit_rbf(points, points)
    assert_in_delta 0.3, vector.call([0.2, 0.3]).last, DELTA
    assert_equal 3, vector.derivatives([0.2, 0.3], second: true).size
    %i[shepard modified_shepard mstab].each do |method|
      model, = Alglib.interpolate_scattered(points, points, method: method, radius: 2.0)
      assert_in_delta 1, model.call([1, 1]).first, DELTA
    end
  end
end
