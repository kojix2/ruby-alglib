# frozen_string_literal: true

require_relative '../test_helper'

class QuadraticProblemTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_defaults_and_objective_parameters
    problem = RAW.qpxproblemcreate(2)
    assert_kind_of RAW::QPXProblem, problem
    assert_equal 2, RAW.qpxproblemgetn(problem)
    assert_true RAW.qpxproblemisquadraticobjective(problem)
    assert_false RAW.qpxproblemhasinitialpoint(problem)
    assert_false RAW.qpxproblemhasscale(problem)
    assert_false RAW.qpxproblemhasorigin(problem)
    assert_false RAW.qpxproblemhasquadraticterm(problem)
    assert_equal [1.0, 1.0], RAW.qpxproblemgetinitialpoint(problem)
    assert_equal [1.0, 1.0], RAW.qpxproblemgetscale(problem)
    assert_equal [0.0, 0.0], RAW.qpxproblemgetorigin(problem)
    assert_equal [0.0, 0.0], RAW.qpxproblemgetlinearterm(problem)
    assert_equal [[-Float::INFINITY] * 2, [Float::INFINITY] * 2], RAW.qpxproblemgetbc(problem)
    zero, is_upper = RAW.qpxproblemgetquadraticterm(problem)
    assert_false is_upper
    assert_equal [2, 2], [zero.rows, zero.columns]
    assert_empty RAW.sparseenumerate(zero)

    RAW.qpxproblemsetinitialpoint(problem, [2, 3, nil])
    RAW.qpxproblemsetscale(problem, [0.5, 4])
    RAW.qpxproblemsetorigin(problem, [-1, 2])
    RAW.qpxproblemsetlinearterm(problem, [-4, 1])
    assert_true RAW.qpxproblemhasinitialpoint(problem)
    assert_true RAW.qpxproblemhasscale(problem)
    assert_true RAW.qpxproblemhasorigin(problem)
    assert_equal [2.0, 3.0], RAW.qpxproblemgetinitialpoint(problem)
    assert_equal [0.5, 4.0], RAW.qpxproblemgetscale(problem)
    assert_equal [-1.0, 2.0], RAW.qpxproblemgetorigin(problem)
    assert_equal [-4.0, 1.0], RAW.qpxproblemgetlinearterm(problem)

    hash_matrix = RAW.sparsecreate(2, 2)
    hash_matrix[0, 0] = 2
    hash_matrix[0, 1] = 0.5
    hash_matrix[1, 1] = 3
    RAW.qpxproblemsetquadraticterm(problem, hash_matrix, true)
    copy, upper = RAW.qpxproblemgetquadraticterm(problem)
    assert_true RAW.qpxproblemhasquadraticterm(problem)
    assert_true upper
    assert_equal [[0, 0, 2.0], [0, 1, 0.5], [1, 1, 3.0]], RAW.sparseenumerate(copy)
    hash_matrix[0, 0] = 13
    assert_equal 2.0, RAW.qpxproblemgetquadraticterm(problem).first[0, 0]
  end

  def test_bounds_and_linear_and_quadratic_constraints
    problem = RAW.qpxproblemcreate(2)
    lo = [-1, -Float::INFINITY]
    hi = [Float::INFINITY, 3]
    RAW.qpxproblemsetbc(problem, lo, hi)
    assert_equal [lo, hi], RAW.qpxproblemgetbc(problem)
    assert_raise(ArgumentError) { RAW.qpxproblemsetbc(problem, [1, Float::INFINITY], hi) }
    assert_equal [lo, hi], RAW.qpxproblemgetbc(problem)

    linear = RAW.sparsecreatecrsfromdense([[1, 2]])
    RAW.qpxproblemsetlc2(problem, linear, [0], [3])
    actual, lower, upper, count = RAW.qpxproblemgetlc2(problem)
    assert_equal [[0, 0, 1.0], [0, 1, 2.0]], RAW.sparseenumerate(actual)
    assert_equal [[0.0], [3.0], 1], [lower, upper, count]
    assert_equal 1, RAW.qpxproblemgetmlc(problem)

    square = RAW.sparsecreatecrsfromdense([[1, 0.5], [0, 2]])
    RAW.qpxproblemaddqc2(problem, square, true, [-1, 0], -Float::INFINITY, 5, true)
    actual, is_upper, linear_term, lower, upper, apply_origin = RAW.qpxproblemgetqc2i(problem, 0)
    assert_false is_upper
    assert_equal [[0, 0, 1.0], [1, 0, 0.5], [1, 1, 2.0]], RAW.sparseenumerate(actual)
    assert_equal [[-1.0, 0.0], -Float::INFINITY, 5.0, true], [linear_term, lower, upper, apply_origin]
    assert_equal 1, RAW.qpxproblemgetmqc(problem)
    assert_equal 0, RAW.qpxproblemgetmcc(problem)
    assert_equal 2, RAW.qpxproblemgettotalconstraints(problem)
    assert_raise(RuntimeError) { RAW.qpxproblemgetqc2i(problem, 1) }

    RAW.qpxproblemsetlc2(problem, linear, [], [], 0)
    assert_equal [[], [], 0], RAW.qpxproblemgetlc2(problem).drop(1)
    assert_equal 1, RAW.qpxproblemgettotalconstraints(problem)
  end
end
