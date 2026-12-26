# frozen_string_literal: true

require_relative '../../test_helper'

class LinearProgramTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_dual_simplex_and_interior_point
    state = RAW.minlpcreate(2)
    assert_kind_of RAW::MinLPState, state
    assert_raise(RuntimeError) { RAW.minlpresults(state) }
    RAW.minlpsetcost(state, [1, 2, nil])
    RAW.minlpsetscale(state, [1, 2])
    RAW.minlpsetbc(state, [0, 0], [Float::INFINITY, Float::INFINITY])
    RAW.minlpsetbcall(state, 0, 10)
    RAW.minlpsetbci(state, 0, 0, 2)
    RAW.minlpsetlc(state, [[1, 1, 3]], [1])
    RAW.minlpsetalgodss(state)
    RAW.minlpoptimize(state)
    point, report = RAW.minlpresults(state)
    assert_solution(point, report)
    reference = RReference.evaluate(<<~R)
      constraints <- rbind(diag(2), c(-1, 0), c(0, -1), c(1, 1))
      objective <- function(x) sum(c(1, 2) * x)
      fit <- constrOptim(c(1.75, 2), objective, NULL, constraints, c(0, 0, -2, -10, 3),
                         control = list(reltol = 1e-12), outer.eps = 1e-9)
      list(point = fit$par, value = fit$value, status = fit$convergence)
    R
    assert_equal 0, reference.fetch('status')
    assert_in_delta reference.fetch('value'), report.f, 1e-4
    reference.fetch('point').zip(point).each { |expected, actual| assert_in_delta expected, actual, 1e-4 }

    RAW.minlpsetalgoipm(state, 1e-8)
    assert_raise(RuntimeError) { RAW.minlpresults(state) }
    RAW.minlpsetlc2dense(state, [[1, 1, nil], nil], [3], [Float::INFINITY], 1)
    RAW.minlpoptimize(state)
    output = [nil, nil, :tail]
    point, report = RAW.minlpresultsbuf(state, output)
    assert_same output, point
    assert_equal :tail, output.last
    assert_solution(point, report)
  end

  def test_sparse_constraints_and_appending_rows
    state = RAW.minlpcreate(2)
    RAW.minlpsetcost(state, [1, 2])
    RAW.minlpsetbcall(state, 0, 10)
    matrix = RAW.sparsecreatecrsfromdense([[1, 1]])
    RAW.minlpsetlc2(state, matrix, [3], [Float::INFINITY])
    RAW.minlpaddlc2dense(state, [1, 0], -Float::INFINITY, 2)
    RAW.minlpaddlc2(state, [1, 1], [0.5, 0.5], 1, Float::INFINITY)
    RAW.minlpoptimize(state)
    assert_solution(*RAW.minlpresults(state))
    assert_raise(ArgumentError) { RAW.minlpaddlc2(state, [2], [1], 0, 1) }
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
    assert_raise(ArgumentError) { Alglib.linear_program([-1], upper: [10**400]) }
  end

  def test_linear_program_reports_overflow_without_overwriting_a_results_buffer
    result, report = Alglib.linear_program([Float::MAX], lower: [2], upper: [2])
    assert_nil result
    assert_equal(-8, report.terminationtype)

    state = RAW.minlpcreate(1)
    RAW.minlpsetcost(state, [Float::MAX])
    RAW.minlpsetbc(state, [2], [2])
    RAW.minlpoptimize(state)
    output = [:untouched]
    result, report = RAW.minlpresultsbuf(state, output)
    assert_nil result
    assert_equal(-8, report.terminationtype)
    assert_equal [:untouched], output
  end

  private

  def assert_solution(point, report)
    assert_kind_of RAW::MinLPReport, report
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 2, point[0], 1e-6
    assert_in_delta 1, point[1], 1e-6
    assert_in_delta 4, report.f, 1e-6
    assert_equal 2, report.lagbc.size
    assert_operator report.laglc.size, :>=, 1
    assert_kind_of Array, report.y
    assert_kind_of Array, report.stats
    assert_operator report.iterationscount, :>=, 0
    assert_in_delta 0, report.primalerror, 1e-6
    assert_in_delta 0, report.dualerror, 1e-6
    assert_in_delta 0, report.slackerror, 1e-6
  end
end
