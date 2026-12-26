# frozen_string_literal: true

require_relative '../../test_helper'

class QuadraticProgramConstraintsTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  LOWER = -Float::INFINITY
  UPPER = Float::INFINITY

  def test_signed_and_two_sided_linear_constraints
    sparse = RAW.sparsecreatecrsfromdense([[1, 0, 1]])
    dense = [[0, 1, -1]]
    two_sided = RAW.sparsecreatecrsfromdense([[1, 0]])
    setups = [
      ->(s) { RAW.minqpsetlc(s, [[1, 0, 1]], [-1]) },
      ->(s) { RAW.minqpsetlcsparse(s, sparse, [-1]) },
      ->(s) { RAW.minqpsetlcmixed(s, sparse, [-1], dense, [1]) },
      ->(s) { RAW.minqpsetlcmixedlegacy(s, dense, [1], sparse, [-1]) },
      ->(s) { RAW.minqpsetlc2(s, two_sided, [LOWER], [1]) },
      ->(s) { RAW.minqpsetlc2mixed(s, two_sided, [[0, 1]], [LOWER, -1], [1, UPPER]) },
      ->(s) { RAW.minqpaddlc2dense(s, [1, 0], LOWER, 1) },
      ->(s) { RAW.minqpaddlc2(s, [0, 0], [0.5, 0.5], LOWER, 1) },
      ->(s) { RAW.minqpaddlc2sparsefromdense(s, [1, 0], LOWER, 1) }
    ]
    setups.each do |setup|
      state = centered_program
      setup.call(state)
      assert_solution([1, -1], state)
    end
  end

  def test_quadratic_constraints_and_import
    sparse = RAW.sparsecreatecrsfromdense([[2, 0], [0, 0]])
    setups = [
      ->(s) { RAW.minqpaddqc2(s, sparse, false, [0, 0], LOWER, 1) },
      ->(s) { RAW.minqpaddqc2dense(s, [[2, 0], [0, 0]], false, [0, 0], LOWER, 1) },
      ->(s) { RAW.minqpaddqc2list(s, [0], [0], [2], false, [], [], LOWER, 1) }
    ]
    setups.each do |setup|
      state = centered_program
      assert_equal 0, setup.call(state)
      assert_solution([1, -1], state)
      exported = RAW.minqpexport(state)
      assert_equal 1, RAW.qpxproblemgetmqc(exported)
      imported = RAW.minqpimport(exported)
      RAW.minqpsetalgodensegenipm(imported, 1e-8)
      assert_solution([1, -1], imported)
      RAW.minqpclearqc(imported)
      assert_solution([2, -1], imported)
    end
  end

  def test_second_order_and_power_cones
    setups = [
      ->(s) { RAW.minqpaddsoccprimitive(s, 0, 1, 1) },
      ->(s) { RAW.minqpaddsoccorthogonal(s, [0, 1], [1, 1], [0, 0], 0) },
      ->(s) { RAW.minqpaddpowccprimitive(s, 0, 1, 1, 0.5) },
      ->(s) { RAW.minqpaddpowccorthogonal(s, [0, 1], [1, 1], [0, 0], 0, [0.5]) }
    ]
    setups.each do |setup|
      state = centered_program
      RAW.minqpsetbci(state, 0, 1, 1)
      assert_equal 0, setup.call(state)
      assert_solution([1, 1], state)
      RAW.minqpclearcc(state)
      assert_solution([1, -1], state)
    end
  end

  private

  def centered_program
    state = RAW.minqpcreate(2)
    RAW.minqpsetquadraticterm(state, [[2, 0], [0, 2]], false)
    RAW.minqpsetlinearterm(state, [-4, 2])
    RAW.minqpsetscale(state, [1, 1])
    RAW.minqpsetalgodensegenipm(state, 1e-8)
    state
  end

  def assert_solution(expected, state)
    RAW.minqpoptimize(state)
    actual, report = RAW.minqpresults(state)
    assert_operator report.terminationtype, :>, 0
    expected.zip(actual).each { |a, b| assert_in_delta a, b, 1e-4 }
  end
end
