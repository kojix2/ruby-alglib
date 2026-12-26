# frozen_string_literal: true

require_relative '../../test_helper'

class LinearTestProblemTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_serialized_problem_with_sparse_constraints
    problem = RAW.lptestproblemcreate(2, 4.0)
    assert_kind_of RAW::LPTestProblem, problem
    RAW.lptestproblemsetscale(problem, [1.5, 2.0])
    RAW.lptestproblemsetcost(problem, [1, 2])
    RAW.lptestproblemsetbc(problem, [0, 0], [2, Float::INFINITY])
    RAW.lptestproblemsetlc2(problem, RAW.sparsecreatecrsfromdense([[1, 1]]), [3], [Float::INFINITY])

    text = RAW.lptestproblemserialize(problem)
    restored = RAW.lptestproblemunserialize(text)
    assert_equal 2, RAW.lptestproblemgetn(restored)
    assert_equal 1, RAW.lptestproblemgetm(restored)
    assert_true RAW.lptestproblemhasknowntarget(restored)
    assert_equal 4.0, RAW.lptestproblemgettargetf(restored)
    assert_equal text, RAW.lptestproblemserialize(restored)
    assert_false RAW.lptestproblemhasknowntarget(RAW.lptestproblemcreate(2))
    assert_raise(RuntimeError) { RAW.lptestproblemunserialize('invalid') }
  end
end
