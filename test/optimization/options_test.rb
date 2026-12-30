# frozen_string_literal: true

require_relative '../test_helper'

class OptimizationOptionsTest < Test::Unit::TestCase
  def quadratic(point)
    x = point.first
    [(x - 2)**2, [2 * (x - 2)]]
  end

  def test_optguard_and_preconditioning
    %i[minimize_lbfgs minimize_cg minimize_bounded minimize_constrained].each do |solver|
      point, report, checks = Alglib.public_send(solver, [0], scale: [2], preconditioner: [2],
                                                check_gradient: 1e-4, check_smoothness: true, &method(:quadratic))
      assert_in_delta 2, point.first, DELTA
      assert_operator report.terminationtype, :>, 0
      assert_false checks.report.badgradsuspected
      assert_kind_of Array, checks.test0
      assert_kind_of Array, checks.test1
    end
    point, = Alglib.minimize_lbfgs([0], preconditioner: [[2]], &method(:quadratic))
    assert_in_delta 2, point.first, DELTA
    point, = Alglib.minimize_cg([0], diff_step: 1e-5, method: :hybrid, max_step: 1, initial_step: 0.5) do |x|
      quadratic(x).first
    end
    assert_in_delta 2, point.first, DELTA
  end

  def test_stop_and_invalid_options
    %i[minimize_lbfgs minimize_cg minimize_bounded minimize_constrained].each do |solver|
      result = Alglib.public_send(solver, [0], progress: ->(_x, _f) { :stop }, &method(:quadratic))
      assert_equal 2, result.size
      assert_equal 8, result.last.terminationtype
      assert_raise(ArgumentError) { Alglib.public_send(solver, [0], scale: [0], &method(:quadratic)) }
      assert_raise(ArgumentError) { Alglib.public_send(solver, [0], preconditioner: [-1], &method(:quadratic)) }
      assert_raise(ArgumentError) { Alglib.public_send(solver, [0], diff_step: 0.1, check_gradient: 0.1) { 0 } }
    end
  end

  def test_residuals_and_diagnostics
    residual = ->((x)) { [x - 2] }
    jacobian = ->(_) { [[1]] }
    point, _, checks = Alglib.minimize_least_squares([0], residuals: 1, scale: [2], jacobian: jacobian,
                                                     check_gradient: 1e-4, max_step: 1, &residual)
    assert_in_delta 2, point.first, DELTA
    assert_false checks.report.badgradsuspected
    point, = Alglib.minimize_least_squares([0], residuals: 1, acceleration: false, nonmonotonic_steps: 1,
                                           difference_formula: :central, &residual)
    assert_in_delta 2, point.first, DELTA
    point, = Alglib.solve_nonlinear([0], jacobian: jacobian, max_step: 1, progress: ->(*) {}, &residual)
    assert_in_delta 2, point.first, DELTA
    point, = Alglib.fit_nonlinear_least_squares([[1], [2], [3]], [2, 4, 6], initial: [1], scale: [1],
                                                difference_formula: :central, progress: ->(*) {}) do |p, x|
      p.first * x.first
    end
    assert_in_delta 2, point.first, DELTA
  end

  def test_program_options
    point, = Alglib.linear_program([1], lower: [2], scale: [3])
    assert_in_delta 2, point.first, DELTA
    %i[dense_ipm sparse_ipm quick hybrid augmented_lagrangian sparse_equality].each do |method|
      point, = Alglib.quadratic_program([[2]], scale: :auto, origin: [2], method: method)
      assert_in_delta 2, point.first, DELTA
    end
    point, = Alglib.minimize_nonlinear([0], scale: [1], method: :sqp_bfgs, difference_formula: :central,
                                       function_tolerance: 1e-9) { |(x)| [(x - 2)**2] }
    assert_in_delta 2, point.first, DELTA
    point, = Alglib.minimize_mixed_integer([0], integers: [0], lower: [0], upper: [4], scale: [1],
                                           tree: :small, gap: 0.001, subsolver: :sqp, step_tolerance: 1e-8,
                                           function_tolerance: 1e-9, timeout: 10) do |(v)|
      [[(v - 1.8)**2], [[2 * (v - 1.8)]]]
    end
    assert_in_delta 2, point.first, DELTA
  end

  def test_tempering
    temperatures = { count: 3, maximum: 4, adaptation: [0.05, 1000] }
    sample, = Alglib.mcmc([0], epochs: 5, seed: 7, scale: [1], temperatures: temperatures,
                           progress: ->(*) {}) { |(v)| -v**2 }
    assert_not_empty sample.points
    assert_equal sample.log_densities.size, sample.points.size
  end

  def test_cones
    [{}, { powers: [0.5] }].each do |options|
      cone = { indices: [0, 1], **options }
      point, = Alglib.quadratic_program([[2, 0], [0, 2]], linear: [-4, 2], lower: [1, nil], upper: [1, nil],
                                         cones: [cone])
      assert_in_delta 1, point.last, DELTA
    end
    assert_raise(ArgumentError) { Alglib.quadratic_program([[1]], cones: [{ indices: [0], powers: [1.1] }]) }
    assert_raise(ArgumentError) { Alglib.quadratic_program([[1]], cones: [{ indices: [1] }]) }
  end

  def test_alternative_search_methods
    x, = Alglib.minimize_bounded([0], lower: [-3], upper: [3], method: :active_set, cg_method: :dai_yuan,
                                 max_step: 1, progress: ->(*) {}, &method(:quadratic))
    assert_in_delta 2, x.first, DELTA
    x, = Alglib.minimize_nonlinear([0], method: :orbit, radius: 0.2, max_evaluations: 100,
                                   lower: [-5], upper: [5]) { |(v)| (v - 2)**2 }
    assert_in_delta 2, x.first, 0.01
    x, = Alglib.minimize_derivative_free([0], lower: [-5], upper: [5], epochs: 100, seed: 3,
                                         strategy: :rand_1, crossover: 0.8, weight: 0.7,
                                         timers: true, penalty: [1, 2]) { |(v)| (v - 1)**2 }
    assert_in_delta 1, x.first, 0.001
    x, = Alglib.minimize_mixed_integer([1, 0], integers: [0, 1], lower: [0, 0], upper: [4, 4],
                                       method: :mivns, budget: 200, batch_size: 4, objective_variables: [0, 1],
                                       nonlinear: { upper: [9] }, constraint_variables: [[0]]) do |a, b|
      [(a - 2)**2 + (b - 1)**2, a**2]
    end
    assert_equal [2, 1], x
  end

  def test_nonlinear_methods_and_hard_constraints
    %i[interior_point augmented_lagrangian sl1qp sl1qp_bfgs sqp_bfgs gipm].each do |method|
      x, _, check = Alglib.minimize_nonlinear([0], method: method, diff_step: nil, check_gradient: 1e-4,
                                              check_smoothness: true, max_iterations: 100) do |(v)|
        [[(v - 1)**2], [[2 * (v - 1)]]]
      end
      assert_in_delta 1, x.first, DELTA
      assert_false check.report.badgradsuspected
    end
    x, = Alglib.minimize_nonlinear([0.5], nonlinear: { upper: [1] }, hard_constraints: [0]) do |(v)|
      [(v - 2)**2, v**2]
    end
    assert_in_delta 1, x.first, DELTA
    assert_raise(ArgumentError) { Alglib.minimize_nonlinear([0], linear_variables: [1]) { 1 } }
  end

  def test_mcmc_continuation
    stream = Alglib.mcmc_batches([0], epochs: 5, seed: 17) { |(v)| -v**2 }
    a, b = stream.take(2).map { |sample, _| sample.points }
    assert_equal 40, a.size
    assert_equal 40, b.size
    assert_not_equal a, b
    stopped = Alglib.mcmc_batches([0], epochs: 5, seed: 17, progress: ->(*) { :stop }) { |(v)| -v**2 }
    assert_equal 1, stopped.take(2).size
  end
end
