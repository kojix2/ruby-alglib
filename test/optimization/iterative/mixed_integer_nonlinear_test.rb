# frozen_string_literal: true

require_relative '../../test_helper'

class MixedIntegerNonlinearTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  INF = Float::INFINITY

  def test_branch_and_bound_with_dense_jacobian
    state = RAW.minlpsolvercreate([0, 0, nil], 2)
    assert_kind_of RAW::MinLPSolverState, state
    RAW.minlpsolversetbc(state, [0, 0], [4, 4])
    RAW.minlpsolversetintkth(state, 0)
    RAW.minlpsolvermarkaslinearvar(state, 1)
    RAW.minlpsolversetscale(state, [1, 1])
    RAW.minlpsolversetobjectivemaskdense(state, [true, true])
    RAW.minlpsolversetlc2dense(state, [[1, -1]], [-INF], [0])
    matrix = RAW.sparsecreatecrsfromdense([[1, -1]])
    RAW.minlpsolversetlc2(state, matrix, [-INF], [0])
    RAW.minlpsolversetlc2mixed(state, matrix, [[0, 1]], [-INF, 0], [0, 4])
    RAW.minlpsolveraddlc2dense(state, [0, 1], 0, INF)
    RAW.minlpsolveraddlc2(state, [1], [1], -INF, 4)
    RAW.minlpsolveraddlc2sparsefromdense(state, [1, 0], 0, 4)
    RAW.minlpsolversetnlc2(state, [-INF], [9])
    RAW.minlpsolveraddnlc2(state, 0, INF)
    RAW.minlpsolveraddnlc2masked(state, -INF, 5, [0])
    RAW.minlpsolversetalgobbsync(state, 1)
    RAW.minlpsolversetbbsyncprofilelargetree(state)
    RAW.minlpsolversetbbsyncprofilesmalltree(state)
    RAW.minlpsolversetbbsyncsubsolveripm(state)
    RAW.minlpsolversetbbsyncsubsolversqp(state)
    RAW.minlpsolversetpdgap(state, 1e-8)
    RAW.minlpsolversetctol(state, 1e-7)
    RAW.minlpsolversetsubsolverepsf(state, 1e-9)
    RAW.minlpsolversetsubsolverepsx(state, 1e-8)
    RAW.minlpsolversetmultistarts(state, 1)
    RAW.minlpsolversettimeout(state, 6)
    RAW.minlpsolverfavorinternalparallelism(state)
    RAW.minlpsolvercautiousinternalparallelism(state)
    RAW.minlpsolvernoadaptiveinternalparallelism(state)

    objective = ->((x, y)) {
      [[(x - 1.4)**2 + 0.2 * y, x**2, y, x], [[2 * (x - 1.4), 0.2], [2 * x, 0], [0, 1], [1, 0]]]
    }
    RAW.minlpsolveroptimize(state, objective)
    point, report = RAW.minlpsolverresults(state)
    assert_kind_of RAW::MinLPSolverReport, report
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 1.0, point[0], 1e-6
    assert_in_delta 1.0, point[1], 1e-6
    assert_in_delta 0.36, report.f, 1e-6
    assert_operator report.nfev, :>, 0
    assert_operator report.nsubproblems, :>, 0
    assert_operator report.ntreenodes, :>, 0
    assert_operator report.nnodesbeforefeasibility, :>=, -1
    assert_operator report.pdgap, :>=, 0

    RAW.minlpsolverrestartfrom(state, [2, 2])
    RAW.minlpsolveroptimize(state, objective)
    output = [nil, nil, :tail]
    point, report = RAW.minlpsolverresultsbuf(state, output)
    assert_same output, point
    assert_equal :tail, point.last
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 1.0, point[0], 1e-6
  end

  def test_sparse_jacobian
    state = RAW.minlpsolvercreate([0], nil, true)
    RAW.minlpsolversetbc(state, [0], [3])
    RAW.minlpsolversetintkth(state, 0)
    RAW.minlpsolversetalgobbsync(state, 1)
    RAW.minlpsolveroptimize(state, lambda { |(x)|
      [[(x - 1.6)**2], RAW.sparsecreatecrsfromdense([[2 * (x - 1.6)]])]
    })
    point, report = RAW.minlpsolverresults(state)
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 2.0, point[0], 1e-8
  end

  def test_derivative_free_integer_batches
    state = RAW.minlpsolvercreate([1, 0])
    RAW.minlpsolversetbc(state, [0, 0], [4, 4])
    RAW.minlpsolversetintkth(state, 0)
    RAW.minlpsolversetintkth(state, 1)
    RAW.minlpsolversetalgomivns(state, 200, 6, 4)
    RAW.minlpsolveraddlc2dense(state, [1, 1], 1, INF)
    RAW.minlpsolversetobjectivemaskdense(state, [true, true])
    RAW.minlpsolveraddnlc2masked(state, -INF, 9, [0])
    request = RAW.minlpsolveriteration(state)
    while request
      kind, points = request
      assert_equal :values, kind
      results = points.map do |x, y|
        assert_in_delta x.round, x, 1e-9
        assert_in_delta y.round, y, 1e-9
        [(x - 2)**2 + (y - 1)**2, x**2]
      end
      request = RAW.minlpsolveriteration(state, results)
    end
    point, report = RAW.minlpsolverresults(state)
    assert_operator report.terminationtype, :>, 0
    assert_equal [2.0, 1.0], point
    assert_in_delta 0.0, report.f, 1e-9
  end
end
