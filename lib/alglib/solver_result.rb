# frozen_string_literal: true

module Alglib
  # Use only for solvers whose positive termination codes leave a usable result.
  def self.solver_result(value, report)
    [report.terminationtype.positive? ? value : nil, report]
  end
  private_class_method :solver_result
end
