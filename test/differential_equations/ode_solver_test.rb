# frozen_string_literal: true

require_relative '../test_helper'

class OdeTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_oscillator_solves_a_system_of_equations
    points = [0.0, Math::PI / 2, Math::PI]
    result = Alglib.solve_ode([1.0, 0.0], points) do |y, _x|
      [y[1], -y[0]]
    end
    assert_equal 2, result.size
    solution, report = result
    assert_kind_of Alglib::ODESolution, solution
    assert_solution [[1, 0], [0, -1], [-1, 0]], points, solution.points, solution.values
    assert_kind_of RAW::ODESolverReport, report
    assert_equal 1, report.terminationtype
    assert_operator report.nfev, :>, 0
  end

  def test_forced_equation_matches_r_quadrature
    points = [0.0, 0.2, 0.7, 1.2, 2.0]
    forcing = ->(time) { Math.exp(-time**2) }
    solution, report = Alglib.solve_ode([0.25], points, tolerance: 1e-9, initial_step: 0.05) do |_y, time|
      [forcing.call(time)]
    end
    reference = RReference.evaluate(<<~R, points: points)
      vapply(points, function(time) {
        0.25 + integrate(function(t) exp(-t^2), 0, time, rel.tol = 1e-12)$value
      }, numeric(1))
    R

    assert_equal 1, report.terminationtype
    assert_solution reference.map { |value| [value] }, points, solution.points, solution.values
  end

  def test_descending_grid_and_explicit_input_lengths
    state = RAW.odesolverrkck([Math.exp(1), :unused], [1.0, 0.5, 0, :unused], 1e-9, 0.0, 1, 3)
    assert_kind_of RAW::ODESolverState, state
    RAW.odesolversolve(state, ->(y, _x) { [y.first] })
    xs, ys, report = RAW.odesolverresults(state)
    expected = [1.0, 0.5, 0.0]
    assert_solution expected.map { |x| [Math.exp(x)] }, expected, xs, ys
    assert_equal 1, report.terminationtype
  end

  def test_reverse_communication_keeps_query_available_after_invalid_derivative
    state = RAW.odesolverrkck([1.0], [0, 0.25, 0.5], 1e-8)
    assert_raise(RuntimeError) { RAW.odesolverresults(state) }
    assert_raise(ArgumentError) { RAW.odesolveriteration(state, [1]) }
    query = RAW.odesolveriteration(state)
    assert_raise(ArgumentError) { RAW.odesolveriteration(state, 2) }
    assert_raise(ArgumentError) { RAW.odesolveriteration(state, [1, 2]) }
    assert_raise(ArgumentError) { RAW.odesolveriteration(state, [Float::NAN]) }
    while query
      y, x = query
      assert_equal 1, y.length
      assert_kind_of Float, x
      query = RAW.odesolveriteration(state, [y.first])
    end
    assert_nil RAW.odesolveriteration(state)
    xs, ys, report = RAW.odesolverresults(state)
    assert_solution [[1.0], [Math.exp(0.25)], [Math.exp(0.5)]], [0, 0.25, 0.5], xs, ys
    assert_equal 1, report.terminationtype
  end

  def test_duplicate_grid_points_return_the_native_error_report
    state = RAW.odesolverrkck([1.0], [0.0, 0.0], 1e-8)
    RAW.odesolversolve(state, ->(_y, _x) { flunk('no derivative should be requested') })
    xs, ys, report = RAW.odesolverresults(state)
    assert_equal [], xs
    assert_equal [], ys
    assert_equal(-2, report.terminationtype)
  end

  def test_callback_can_resume_after_a_ruby_exception
    state = RAW.odesolverrkck([1.0], [0, 1], 1e-8)
    callback_error = Class.new(StandardError).new('retry')
    raised = assert_raise(callback_error.class) do
      RAW.odesolversolve(state, lambda { |_y, _x|
        assert_raise(RuntimeError) { RAW.odesolveriteration(state) }
        raise callback_error
      })
    end
    assert_same callback_error, raised
    RAW.odesolversolve(state, ->(y, _x) { [y.first] })
    assert_in_delta Math.exp(1), RAW.odesolverresults(state)[1].last.first, 1e-6
  end

  def test_ruby_solver_rejects_a_nonmonotonic_grid
    assert_raise(ArgumentError) { Alglib.solve_ode([1], [0, 1, 0.5]) { |y, _t| y } }
    assert_raise(ArgumentError) { Alglib.solve_ode([1], [0, 0]) { |y, _t| y } }
    assert_raise(ArgumentError) { Alglib.solve_ode([1], [2**53, 2**53 + 1]) { |y, _t| y } }
    assert_raise(ArgumentError) { Alglib.solve_ode([1], [0, 1], tolerance: Rational(1, 10**400)) { |y, _t| y } }
  end

  def test_nonfinite_derivatives_raise_on_the_first_evaluation
    [Float::NAN, Float::INFINITY, -Float::INFINITY].each do |derivative|
      count = 0
      assert_raise(ArgumentError) do
        Alglib.solve_ode([1], [0, 1]) do
          count += 1
          flunk('invalid derivative was accepted') if count > 1
          [derivative]
        end
      end
      assert_equal 1, count
    end
  end

  def test_numerical_overflow_returns_a_failed_report
    solution, report = Alglib.solve_ode([1], [0, 2], initial_step: 2.0) do |y, t|
      assert y.all?(&:finite?)
      assert_predicate t, :finite?
      [Float::MAX]
    end
    assert_nil solution
    assert_equal(-8, report.terminationtype)
    assert_operator report.nfev, :>, 0

    state = RAW.odesolverrkck([Float::MAX * 0.9], [0, 1], 1e-8, 1.0)
    RAW.odesolversolve(state, ->(_y, t) { [t == 0.875 ? Float::MAX : 0.0] })
    points, values, report = RAW.odesolverresults(state)
    assert_empty points
    assert_empty values
    assert_equal(-8, report.terminationtype)
    assert_equal 6, report.nfev
  end

  private

  def assert_solution(expected, expected_grid, actual_grid, actual)
    assert_equal expected_grid, actual_grid
    assert_equal expected.size, actual.size
    expected.zip(actual).each do |left, right|
      assert_equal left.size, right.size
      left.zip(right).each { |a, b| assert_in_delta a, b, 1e-6 }
    end
  end
end
