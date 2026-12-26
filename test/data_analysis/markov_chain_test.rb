# frozen_string_literal: true

require_relative '../test_helper'

class MarkovChainTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_estimation_with_equality_bound_and_linear_constraints
    state = RAW.mcpdcreate(2)
    assert_kind_of RAW::MCPDState, state
    RAW.mcpdaddtrack(state, [[1, 0], [0.8, 0.2], nil], 2)
    RAW.mcpdaddtrack(state, [[0, 1], [0.25, 0.75]])
    RAW.mcpdsettikhonovregularizer(state, 0.0)
    RAW.mcpdsetprior(state, [[1, 0], [0, 1]])
    RAW.mcpdsetpredictionweights(state, [1, 2, nil])
    RAW.mcpdsetec(state, [[Float::NAN, Float::NAN], [Float::NAN, Float::NAN]])
    RAW.mcpdaddec(state, 1, 0, 0.2)
    RAW.mcpdsetbc(state, [[0, -Float::INFINITY], [0, 0]], [[1, Float::INFINITY], [1, 1]])
    RAW.mcpdaddbc(state, 0, 1, 0.1, 0.4)
    RAW.mcpdsetlc(state, [[0, 1, 0, 0, 0.25], nil], [0], 1)

    RAW.mcpdsolve(state)
    matrix, report = RAW.mcpdresults(state)
    assert_kind_of RAW::MCPDReport, report
    assert_operator report.terminationtype, :>, 0
    assert_operator report.nfev, :>, 0
    assert_operator report.inneriterationscount, :>=, 0
    assert_operator report.outeriterationscount, :>=, 0
    assert_transition [[0.8, 0.25], [0.2, 0.75]], matrix

    RAW.mcpdsetlc(state, [], [])
    RAW.mcpdaddbc(state, 0, 1, 0.4, 0.4)
    RAW.mcpdsolve(state)
    matrix, report = RAW.mcpdresults(state)
    assert_operator report.terminationtype, :>, 0
    assert_transition [[0.8, 0.4], [0.2, 0.6]], matrix
  end

  def test_entry_and_exit_states
    entry = RAW.mcpdcreateentry(2, 0)
    RAW.mcpdaddtrack(entry, [[1, 0], [0, 1]])
    RAW.mcpdsolve(entry)
    assert_transition [[0, 0], [1, 1]], RAW.mcpdresults(entry).first

    exit_state = RAW.mcpdcreateexit(2, 1)
    RAW.mcpdaddtrack(exit_state, [[1, 0], [0.7, 0.3]])
    RAW.mcpdsolve(exit_state)
    assert_transition [[0.7, 0], [0.3, 0]], RAW.mcpdresults(exit_state).first

    both = RAW.mcpdcreateentryexit(3, 0, 2)
    RAW.mcpdaddtrack(both, [[1, 0, 0], [0, 0.8, 0.2]])
    RAW.mcpdaddtrack(both, [[0, 1, 0], [0, 0.9, 0.1]])
    RAW.mcpdsolve(both)
    assert_transition [[0, 0, 0], [0.8, 0.9, 0], [0.2, 0.1, 0]], RAW.mcpdresults(both).first
    assert_raise(RuntimeError) { RAW.mcpdcreateentryexit(3, 1, 1) }
  end

  private

  def assert_transition(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each do |expected_row, actual_row|
      assert_equal expected_row.size, actual_row.size
      expected_row.zip(actual_row).each { |a, b| assert_in_delta a, b, 1e-5 }
    end
  end
end
