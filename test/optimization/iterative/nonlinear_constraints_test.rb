# frozen_string_literal: true

require_relative '../../test_helper'

class NonlinearConstraintsTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  INF = Float::INFINITY

  def test_dense_nonlinear_program_with_gradient_checks
    state = RAW.minnlccreate([0.5, 0, nil], 2)
    assert_kind_of RAW::MinNLCState, state
    RAW.minnlcsetalgosqp(state)
    RAW.minnlcsetbc(state, [-2, -3], [2.5, 3])
    RAW.minnlcsetlc(state, [[0, 1, 2]], [-1])
    RAW.minnlcsetlc2dense(state, [[0, 1]], [-2], [2])
    sparse = RAW.sparsecreatecrsfromdense([[0, 1]])
    RAW.minnlcsetlc2(state, sparse, [-2], [2])
    RAW.minnlcsetlc2mixed(state, sparse, [[1, 0]], [-2, -2], [2, 2])
    RAW.minnlcaddlc2dense(state, [1, 0], -2, 2)
    RAW.minnlcaddlc2(state, [1], [1], -2, 2)
    RAW.minnlcaddlc2sparsefromdense(state, [0, 1], -2, 2)
    RAW.minnlcsetnlc(state, 0, 1)
    RAW.minnlcsetscale(state, [1, 1])
    RAW.minnlcsetstpmax(state, 0)
    RAW.minnlcsetcond3(state, 0, 1e-7, 150)
    RAW.minnlcoptguardgradient(state, 1e-4)
    RAW.minnlcoptguardsmoothness(state)
    RAW.minnlcoptimize(state, lambda { |(x, y)|
      [[(x - 2)**2 + (y + 1)**2, x**2 - 1], [[2 * (x - 2), 2 * (y + 1)], [2 * x, 0]]]
    })
    point, report = RAW.minnlcresults(state)
    assert_kind_of RAW::MinNLCReport, report
    assert_solution([1, -1], point, report)
    assert_in_delta 1, report.f, 1e-5
    assert_in_delta 0, report.bcerr, 1e-6
    assert_in_delta 0, report.lcerr, 1e-6
    assert_in_delta 0, report.nlcerr, 1e-6
    assert_false RAW.minnlcoptguardresults(state).badgradsuspected
    RAW.minnlcoptguardnonc1test0results(state).each { |r| assert_kind_of RAW::OptGuardNonC1Test0Report, r }
    RAW.minnlcoptguardnonc1test1results(state).each { |r| assert_kind_of RAW::OptGuardNonC1Test1Report, r }
  end

  def test_sparse_nonlinear_ipm_with_a_hard_constraint
    state = RAW.minnlccreate([0.5, 0.5], nil, true)
    RAW.minnlcsetalgonlpipm(state)
    RAW.minnlcsetnlc2(state, [-INF], [1])
    RAW.minnlcmarkashardnlc(state, 0, true)
    RAW.minnlcmarkaslinearvar(state, 1)
    RAW.minnlcsetbc(state, [-3, 0], [3, 3])
    RAW.minnlcsetcond(state, 1e-7, 150)
    RAW.minnlcoptimize(state, lambda { |(x, y)|
      values = [(x - 2)**2 + y, x**2]
      jacobian = RAW.sparsecreatecrsfromdense([[2 * (x - 2), 1], [2 * x, 0]])
      [values, jacobian]
    })
    point, report = RAW.minnlcresults(state)
    assert_solution([1, 0], point, report)
    assert_kind_of Array, report.lagbc
    assert_kind_of Array, report.lagnlc
    assert_operator report.sclfeaserr, :<, 1e-5
  end

  def test_solver_algorithms_and_state_reinitialization
    state = RAW.minnlccreate([0])
    {
      minnlcsetalgoaul2: [0],
      minnlcsetalgosl1qp: [],
      minnlcsetalgosl1qpbfgs: [],
      minnlcsetalgosqpbfgs: [],
      minnlcsetalgogipm2: []
    }.each do |algorithm, args|
      RAW.minnlccreatebuf(state, [0])
      RAW.public_send(algorithm, state, *args)
      RAW.minnlcsetbc(state, [-5], [5])
      RAW.minnlcsetcond(state, 1e-8, 150)
      RAW.minnlcoptimize(state, ->((x)) { [[(x - 2)**2], [[2 * (x - 2)]]] })
      point, report = RAW.minnlcresults(state)
      assert_solution([2], point, report)
    end

    RAW.minnlccreatefbuf(state, [0, 0], 1e-5)
    RAW.minnlcsetnumdiff(state, 2)
    RAW.minnlcsetcond(state, 1e-7, 100)
    request = RAW.minnlciteration(state)
    while request
      kind, points = request
      assert_equal :values, kind
      request = RAW.minnlciteration(state, points.map { |x, y| [(x - 2)**2 + (y + 1)**2] })
    end
    output = [nil, nil, :tail]
    point, report = RAW.minnlcresultsbuf(state, output)
    assert_same output, point
    assert_equal :tail, point.last
    assert_solution([2, -1], point, report)
  end

  def test_derivative_free_orbit_and_termination
    state = RAW.minnlccreatef([0], 1e-5)
    RAW.minnlcsetalgoorbit(state, 0.2, 100)
    RAW.minnlcsetbc(state, [-5], [5])
    RAW.minnlcsetcond(state, 1e-7, 100)
    RAW.minnlcoptimize(state, ->((x)) { [(x - 2)**2] })
    point, report = RAW.minnlcresults(state)
    assert_solution([2], point, report)

    RAW.minnlcrestartfrom(state, [0])
    RAW.minnlcsetxrep(state, true)
    RAW.minnlcoptimize(state, ->((x)) { [(x - 2)**2] }, nil, ->(_x, _f) { RAW.minnlcrequesttermination(state) })
    assert_equal 8, RAW.minnlcresults(state).last.terminationtype
  end

  private

  def assert_solution(expected, point, report)
    assert_operator report.terminationtype, :>, 0
    expected.zip(point).each { |a, b| assert_in_delta a, b, 5e-4 }
  end
end
