# frozen_string_literal: true

require_relative '../test_helper'

class SolversTest < Test::Unit::TestCase
  def test_active_set
    x, = Alglib.minimize_bounded([0], lower: [-3], upper: [1], method: :active_set) do |(v)|
      [(v - 2)**2, [2 * (v - 2)]]
    end
    assert_in_delta 1, x.first, DELTA
  end

  def test_differentiable_solvers
    visited = []
    x, report = Alglib.minimize_cg([0], progress: ->(p, _) { visited << p }) { |(v)| [(v - 2)**2, [2 * (v - 2)]] }
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 2, x.first, DELTA
    assert_not_empty visited
    constraints = { matrix: [[1, 1], [1, -1]], lower: [nil, 0], upper: [2, 0] }
    x, = Alglib.minimize_constrained([0, 0], constraints: constraints, diff_step: 1e-5) do |a, b|
      (a - 2)**2 + (b - 2)**2
    end
    x.each { |v| assert_in_delta 1, v, DELTA }
    assert_raise(ArgumentError) { Alglib.minimize_cg([0]) }
    assert_raise(ArgumentError) { Alglib.minimize_constrained([0], lower: [3], upper: [2]) { 0 } }
  end

  def test_least_squares
    residuals = ->((x, y)) { [x - 1, y + 2] }
    %i[lm dfolsa two_point].each do |method|
      point, report = Alglib.minimize_least_squares([0, 0], method: method, residuals: 2, &residuals)
      assert_operator report.terminationtype, :>, 0
      assert_in_delta 1, point[0], DELTA
      assert_in_delta(-2, point[1], DELTA)
    end
    point, = Alglib.minimize_least_squares([0, 0], residuals: 2, jacobian: ->(_) { [[1, 0], [0, 1]] },
                                           upper: [0.5, nil], &residuals)
    assert_in_delta 0.5, point.first, DELTA
    assert_raise(ArgumentError) { Alglib.minimize_least_squares([0], residuals: 0, &residuals) }
  end

  def test_nonlinear_solvers
    %i[sqp interior_point].each do |method|
      point, = Alglib.minimize_nonlinear([0.5], nonlinear: { upper: [1] }, method: method) { |(x)| [(x - 2)**2, x**2] }
      assert_in_delta 1, point.first, 1e-4
    end
    x, = Alglib.minimize_nonsmooth([0]) { |(v)| (v - 2).abs }
    assert_in_delta 2, x.first, 1e-3
    x, = Alglib.minimize_derivative_free([0], lower: [-5], upper: [5], seed: 1) { |(v)| (v - 2)**2 }
    assert_in_delta 2, x.first, 1e-4
    x, = Alglib.minimize_mixed_integer([0], integers: [0], lower: [0], upper: [4]) do |(v)|
      [[(v - 1.8)**2], [[2 * (v - 1.8)]]]
    end
    assert_in_delta 2, x.first, DELTA
    assert_raise(ArgumentError) { Alglib.minimize_nonlinear([0], nonlinear: {}) { 0 } }
    assert_raise(ArgumentError) { Alglib.minimize_mixed_integer([0], integers: [1], lower: [0], upper: [4]) { 0 } }
  end

  def test_pareto_front
    front, report = Alglib.minimize_multiobjective([1], objectives: 2, front_size: 5) { |(x)| [x**2, (x - 2)**2] }
    assert_operator report.terminationtype, :>, 0
    assert_operator front.size, :>=, 2
    front.each do |solution|
      x = solution.point.first
      assert_in_delta x**2, solution.objectives.first, DELTA
      assert_in_delta (x - 2)**2, solution.objectives.last, DELTA
    end
  end

  def test_programs
    constraints = { matrix: Alglib.sparse_matrix([[1, 1]]), lower: [3] }
    %i[simplex interior_point].each do |method|
      x, = Alglib.linear_program([1, 2], lower: [0, 0], constraints: constraints, method: method)
      assert_in_delta 3, x.first, DELTA
    end
    q = [[2, 0], [0, 2]]
    [q, Alglib.sparse_matrix(q)].each do |matrix|
      x, = Alglib.quadratic_program(matrix, linear: [-4, 2], quadratic_constraints: [{ matrix: matrix, upper: 1 }])
      assert_in_delta 1, x.sum { |v| v**2 }, 1e-4
    end
  end
end
