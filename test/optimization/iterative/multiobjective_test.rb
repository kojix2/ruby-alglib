# frozen_string_literal: true

require_relative '../../test_helper'

class MultiobjectiveTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_pareto_front_of_two_quadratics
    state = RAW.minmocreate(2, [1, 0.2])
    assert_kind_of RAW::MinMOState, state
    RAW.minmosetalgonbi(state, 7, true)
    RAW.minmosetbc(state, [-0.5, -2], [2.5, 2])
    RAW.minmosetlc2dense(state, [[0, 1]], [-1], [1])
    matrix = RAW.sparsecreatecrsfromdense([[0, 1]])
    RAW.minmosetlc2(state, matrix, [-1], [1])
    RAW.minmosetlc2mixed(state, matrix, [[1, 0]], [-1, 0], [1, 2])
    RAW.minmoaddlc2dense(state, [0, 1], -2, 2)
    RAW.minmoaddlc2(state, [1], [1], -2, 2)
    RAW.minmoaddlc2sparsefromdense(state, [0, 1], -2, 2)
    RAW.minmosetnlc2(state, [-Float::INFINITY], [0.5])
    RAW.minmosetscale(state, [1, 1])
    RAW.minmosetcond(state, 1e-7, 160)
    RAW.minmosetxrep(state, true)
    RAW.minmooptimize(state, lambda { |(x, y)|
      [[x**2 + y**2, (x - 2)**2 + y**2, y], [[2 * x, 2 * y], [2 * (x - 2), 2 * y], [0, 1]]]
    })
    front, size, report = RAW.minmoresults(state)
    assert_kind_of RAW::MinMOReport, report
    assert_operator report.terminationtype, :>, 0
    assert_equal size, front.size
    assert_operator size, :>=, 2
    assert_in_delta 0, front[0][2], 1e-6
    assert_in_delta 0, front[1][3], 1e-6
    front.each do |x, y, f, g|
      assert_in_delta 0, y, 1e-4
      assert_in_delta x**2, f, 1e-6
      assert_in_delta((x - 2)**2, g, 1e-6)
    end
  end

  def test_numerical_mode_with_manual_steps
    state = RAW.minmocreatef(1, [0.5], 1e-5)
    RAW.minmosetbc(state, [-1], [1])
    RAW.minmosetxrep(state, true)
    RAW.minmorestartfrom(state, [0.8])
    request = RAW.minmoiteration(state)
    assert_equal :values, request.first
    while request
      kind, point = request
      if kind == :progress
        RAW.minmorequesttermination(state)
        request = RAW.minmoiteration(state)
      else
        request = RAW.minmoiteration(state, [point.first**2])
      end
    end
    assert_equal 8, RAW.minmoresults(state).last.terminationtype
  end
end
