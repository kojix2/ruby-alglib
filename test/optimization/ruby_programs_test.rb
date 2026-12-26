# frozen_string_literal: true

require_relative '../test_helper'

class RubyProgramsTest < Test::Unit::TestCase
  def test_bounded_minimization_finds_the_active_upper_bound
    objective = ->(x) { [(x[0] - 2)**2, [2 * (x[0] - 2)]] }
    [nil, 1e-5].each do |step|
      evaluate = step ? ->(x) { objective.call(x).first } : objective
      point, report = Alglib.minimize_bounded([0.5], lower: [0], upper: [1], diff_step: step,
                                                    step_tolerance: 1e-8, &evaluate)
      assert_in_delta 1.0, point.first, 1e-6
      assert_operator report.terminationtype, :>, 0
    end
    assert_raise(ArgumentError) { Alglib.minimize_bounded([0], lower: [2], upper: [1], &objective) }
    assert_raise(ArgumentError) { Alglib.minimize_bounded([0], function_tolerance: -1, &objective) }
  end

  def test_linear_program_matches_r_and_reports_infeasibility
    coefficients = [[1, 1].freeze].freeze
    point, report = Alglib.linear_program([1, 2], lower: [0, 0], upper: [2, nil],
                                                 constraints: { matrix: coefficients, lower: [3] })
    expected = RReference.evaluate(<<~R)
      constrOptim(c(1.75, 2), function(x) sum(c(1, 2) * x), NULL,
                   rbind(diag(2), c(-1, 0), c(1, 1)), c(0, 0, -2, 3),
                   control = list(reltol = 1e-12), outer.eps = 1e-9)$par
    R
    assert_operator report.terminationtype, :>, 0
    expected.zip(point).each { |value, actual| assert_in_delta value, actual, 1e-4 }
    assert_in_delta 4, report.f, 1e-7

    result, failed = Alglib.linear_program([1], lower: [0], upper: [1], constraints: { matrix: [[1]], lower: [2] })
    assert_nil result
    assert_operator failed.terminationtype, :<, 0
    assert_raise(ArgumentError) { Alglib.linear_program([1, 2], constraints: { matrix: [[1]], upper: [2] }) }
  end

  def test_quadratic_program_uses_the_standard_objective_and_checks_the_matrix
    matrix = [[2, 0].freeze, [0, 2].freeze].freeze
    point, report = Alglib.quadratic_program(matrix, linear: [-4, 2], upper: [1, nil])
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 1, point[0], 1e-6
    assert_in_delta(-1, point[1], 1e-6)
    assert_in_delta(-4, report.f, 1e-6)
    assert_raise(ArgumentError) { Alglib.quadratic_program([[2, 0], [1, 2]]) }
    assert_raise(ArgumentError) { Alglib.quadratic_program(matrix, linear: [1]) }
  end
end
