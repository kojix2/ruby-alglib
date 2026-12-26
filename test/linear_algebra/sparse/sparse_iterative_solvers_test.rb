# frozen_string_literal: true

require_relative '../../test_helper'

class SparseIterativeSolversTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def setup
    @matrix = RAW.sparsecreatecrsfromdense([[2, -1, 0], [0, 3, 2], [1, 0, 4]])
    @expected = [2, -1, 3]
    @rhs = [5, 3, 14]
  end

  def test_one_shot_general_and_symmetric_gmres
    values, report = RAW.sparsesolvegmres(@matrix, @rhs, 3, 1e-12, 30)
    assert_converged @expected, values, report
    symmetric = RAW.sparsecreatecrsfromdense([[4, 1], [999, 3]])
    values, report = RAW.sparsesolvesymmetricgmres(symmetric, true, [10, 8])
    assert_converged [2, 2], values, report
  end

  def test_configured_state_can_solve_multiple_systems
    solver = RAW.sparsesolvercreate(3)
    assert_kind_of RAW::SparseSolverState, solver
    assert_raise(RuntimeError) { RAW.sparsesolverresults(solver) }
    RAW.sparsesolversetalgogmres(solver, 3)
    RAW.sparsesolversetcond(solver, 1e-12, 40)
    RAW.sparsesolversetstartingpoint(solver, [1.0, 1.0, 1.0])
    RAW.sparsesolversetxrep(solver, true)
    RAW.sparsesolversolve(solver, @matrix, @rhs)
    assert_converged @expected, *RAW.sparsesolverresults(solver)

    symmetric = RAW.sparsecreatecrsfromdense([[4, 1, 0], [999, 3, 1], [999, 999, 2]])
    RAW.sparsesolversolvesymmetric(solver, symmetric, true, [7, 1, 3])
    assert_converged [2, -1, 2], *RAW.sparsesolverresults(solver)
  end

  def test_out_of_core_protocol_keeps_requests_and_replies_in_order
    solver = RAW.sparsesolvercreate(3)
    assert_raise(RuntimeError) { RAW.sparsesolverooccontinue(solver) }
    assert_raise(RuntimeError) { RAW.sparsesolveroocgetrequestinfo(solver) }
    assert_raise(ArgumentError) { RAW.sparsesolveroocstart(solver, [1, 2]) }
    assert_raise(ArgumentError) { RAW.sparsesolveroocstart(solver, [1, 2, Float::NAN]) }
    RAW.sparsesolveroocstart(solver, @rhs)
    assert_raise(RuntimeError) { RAW.sparsesolveroocstop(solver) }
    assert_raise(RuntimeError) { RAW.sparsesolversetcond(solver, 0.0, 8) }
    assert_raise(RuntimeError) { RAW.sparsesolveroocgetrequestinfo(solver) }
    assert_true RAW.sparsesolverooccontinue(solver)
    assert_equal 0, RAW.sparsesolveroocgetrequestinfo(solver)
    assert_raise(RuntimeError) { RAW.sparsesolverooccontinue(solver) }
    assert_raise(RuntimeError) { RAW.sparsesolveroocgetrequestdata1(solver) }
    assert_raise(ArgumentError) { RAW.sparsesolveroocsendresult(solver, []) }
    respond_to_product(solver)
    assert_raise(RuntimeError) { RAW.sparsesolveroocgetrequestdata(solver) }

    respond_to_product(solver) while RAW.sparsesolverooccontinue(solver)
    assert_converged @expected, *RAW.sparsesolveroocstop(solver)
  end

  def test_progress_reports_allow_requesting_termination_and_reusing_state
    solver = RAW.sparsesolvercreate(3)
    RAW.sparsesolversetalgogmres(solver, 1)
    RAW.sparsesolversetxrep(solver, true)
    RAW.sparsesolversetcond(solver, 1e-15, 120)
    RAW.sparsesolveroocstart(solver, @rhs)
    reports = 0
    while RAW.sparsesolverooccontinue(solver)
      if RAW.sparsesolveroocgetrequestinfo(solver) == 0
        respond_to_product(solver)
      else
        reports += 1
        assert_equal(-1, RAW.sparsesolveroocgetrequestinfo(solver))
        assert_equal 3, RAW.sparsesolveroocgetrequestdata(solver).size
        assert_operator RAW.sparsesolveroocgetrequestdata1(solver), :>=, 0.0
        assert_raise(RuntimeError) { RAW.sparsesolveroocsendresult(solver, [0, 0, 0]) }
        RAW.sparsesolverrequesttermination(solver)
      end
    end
    assert_operator reports, :>, 0
    assert_equal 8, RAW.sparsesolveroocstop(solver)[1].terminationtype

    RAW.sparsesolversetxrep(solver, false)
    RAW.sparsesolversetalgogmres(solver, 3)
    RAW.sparsesolversetcond(solver, 1e-12, 20)
    RAW.sparsesolversolve(solver, @matrix, @rhs)
    assert_converged @expected, *RAW.sparsesolverresults(solver)
  end

  private

  def respond_to_product(solver)
    trial = RAW.sparsesolveroocgetrequestdata(solver)
    RAW.sparsesolveroocsendresult(solver, RAW.sparsemv(@matrix, trial))
  end

  def assert_converged(expected, values, report)
    assert_kind_of RAW::SparseSolverReport, report
    assert_equal 1, report.terminationtype
    assert_operator report.nmv, :>, 0
    assert_operator report.r2, :>=, 0.0
    assert_equal expected.length, values.length
    expected.zip(values).each { |value, got| assert_in_delta value, got, 1e-7 }
  end
end
