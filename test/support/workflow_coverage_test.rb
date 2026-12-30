# frozen_string_literal: true

require_relative '../test_helper'
require_relative '../../script/workflow_coverage'
require 'stringio'

class WorkflowCoverageTest < Test::Unit::TestCase
  HEADER = "status\treason\tfunctions"

  def setup
    @bindings = %w[direct helper buffer protocol future].to_h do |name|
      [['function', name], ["Alglib::Raw.#{name}", 'test.rb']]
    end
    @bindings[['function', 'direct']][0] += ',Alglib.solve,Alglib::Model#call'
    @bindings[['type', 'State']] = ['Alglib::Raw::State', 'test.rb']
  end

  def test_we_count_functions_once_and_leave_new_ones_uncovered
    policy = [HEADER, "internal\tHandled by solve\thelper", "unnecessary\tAllocated by Ruby\tbuffer",
              "excluded\tManual state machine\tprotocol"]
    report = WorkflowCoverage.new(@bindings, policy: policy)
    assert_include report.summary, '3/4 (75.00%)'
    output = StringIO.new
    report.write(output)
    assert_equal 6, output.string.lines.size
    assert_include output.string, "future\tuncovered\t"
    assert_include output.string, "direct\tmapped\tAlglib.solve,Alglib::Model#call"
  end

  def test_reject_invalid_ambiguous_and_stale_classifications
    ["other\twhy\thelper", "excluded\t\thelper", "internal\twhy\thelper helper",
     "internal\twhy\tdirect", "excluded\twhy\tunknown", "unnecessary\twhy\tState"].each do |line|
      assert_raise(RuntimeError) { WorkflowCoverage.new(@bindings, policy: [HEADER, line]) }
    end
  end
end
