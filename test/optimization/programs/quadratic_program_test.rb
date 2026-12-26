# frozen_string_literal: true

require_relative '../../test_helper'

class QuadraticProgramTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  OBJECTIVE = [[2, 0], [0, 2]].freeze

  def test_dense_and_sparse_algorithms
    settings = {
      minqpsetalgodenseaul: [1e-8, 1000, 8],
      minqpsetalgodenseipm: [1e-8],
      minqpsetalgosparseipm: [1e-8],
      minqpsetalgodensegenipm: [1e-8],
      minqpsetalgosparsegenipm: [1e-8],
      minqpsetalgohybridgenipm: [1e-7, 0, 0],
      minqpsetalgoquickqp: [1e-8, 0.0, 1e-8, 100, true],
      minqpsetalgosparseecqp: []
    }
    settings.each do |algorithm, options|
      state = RAW.minqpcreate(2)
      assert_kind_of RAW::MinQPState, state
      if algorithm.to_s.include?('sparse') || algorithm == :minqpsetalgohybridgenipm
        RAW.minqpsetquadratictermsparse(state, RAW.sparsecreatecrsfromdense(OBJECTIVE), true)
      else
        RAW.minqpsetquadraticterm(state, OBJECTIVE, true)
      end
      RAW.minqpsetlinearterm(state, [-4, 2, nil])
      RAW.minqpsetscale(state, [2, 1])
      RAW.minqpsetstartingpoint(state, [0, 0])
      RAW.minqpsetorigin(state, [1, 1])
      RAW.public_send(algorithm, state, *options)
      RAW.minqpoptimize(state)
      point, report = RAW.minqpresults(state)
      assert_solution([3, 0], point, report, algorithm.to_s)
      assert_in_delta(-5.0, report.f, 1e-5)
    end
  end

  def test_bounds_import_export_and_output_buffer
    state = RAW.minqpcreate(2)
    RAW.minqpsetquadraticterm(state, OBJECTIVE, false)
    RAW.minqpsetlinearterm(state, [-4, 2])
    RAW.minqpsetscaleautodiag(state)
    RAW.minqpsetbc(state, [-3, -2], [3, 2])
    RAW.minqpsetbcall(state, -3, 3)
    RAW.minqpsetbci(state, 0, -2, 1)
    RAW.minqpsetlc2dense(state, [[0, 1]], [-2], [3])
    problem = RAW.minqpexport(state)
    assert_kind_of RAW::QPXProblem, problem
    assert_equal [[-2.0, -3.0], [1.0, 3.0]], RAW.qpxproblemgetbc(problem)
    assert_equal 1, RAW.qpxproblemgetmlc(problem)

    imported = RAW.minqpimport(problem)
    assert_raise(RuntimeError) { RAW.minqpresults(imported) }
    RAW.minqpoptimize(imported)
    buffer = [nil, nil, :tail]
    point, report = RAW.minqpresultsbuf(imported, buffer)
    assert_same buffer, point
    assert_equal :tail, point.last
    assert_solution([1, -1], point, report)
    reference = RReference.evaluate(<<~R)
      objective <- function(x) sum(x^2 + c(-4, 2) * x)
      gradient <- function(x) 2 * x + c(-4, 2)
      fit <- optim(c(0, 0), objective, gradient, method = "L-BFGS-B", lower = c(-2, -2), upper = c(1, 3))
      list(point = fit$par, value = fit$value, status = fit$convergence)
    R
    assert_equal 0, reference.fetch('status')
    assert_solution(reference.fetch('point'), point, report)
    assert_in_delta reference.fetch('value'), report.f, 1e-6
    assert_kind_of Array, report.lagbc
    assert_kind_of Array, report.laglc
    assert_kind_of Array, report.lagqc
  end

  def test_quadratic_program_uses_the_standard_objective_and_checks_the_matrix
    matrix = [[2, 0].freeze, [0, 2].freeze].freeze
    point, report = Alglib.quadratic_program(matrix, linear: [-4, 2], upper: [1, nil])
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 1, point[0], 1e-6
    assert_in_delta(-1, point[1], 1e-6)
    assert_in_delta(-4, report.f, 1e-6)

    constraints = { matrix: [[1, 1]], lower: [0.5] }
    point, report = Alglib.quadratic_program(matrix, linear: [-4, 2], upper: [1, nil], constraints: constraints)
    assert_solution [1, -0.5], point, report
    assert_in_delta(-3.75, report.f, 1e-6)

    assert_raise(ArgumentError) { Alglib.quadratic_program([[2, 0], [1, 2]]) }
    assert_raise(ArgumentError) { Alglib.quadratic_program(matrix, linear: [1]) }
  end

  def test_quadratic_program_reports_objective_overflow
    result, report = Alglib.quadratic_program([[Float::MAX]], lower: [3], upper: [3])
    assert_nil result
    assert_equal(-8, report.terminationtype)
  end

  private

  def assert_solution(expected, actual, report, context = nil)
    assert_kind_of RAW::MinQPReport, report
    assert_operator report.terminationtype, :>, 0, context
    expected.zip(actual).each { |a, b| assert_in_delta a, b, 1e-5, context }
    assert_operator report.inneriterationscount, :>=, 0
    assert_operator report.outeriterationscount, :>=, 0
    assert_operator report.nmv, :>=, 0
    assert_operator report.ncholesky, :>=, 0
  end
end
