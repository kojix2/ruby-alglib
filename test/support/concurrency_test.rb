# frozen_string_literal: true

require_relative '../test_helper'

class ConcurrencyTest < Test::Unit::TestCase
  def test_another_ruby_thread_runs_while_svd_is_in_native_code
    size = 380
    matrix = Array.new(size) do |i|
      Array.new(size) { |j| Math.sin(i * 97 + j * 11 + i * j) }.freeze
    end.freeze
    ready = Queue.new
    worker = Thread.new do
      ready << true
      Alglib.svd(matrix, vectors: :none)
    end
    ready.pop

    deadline = Process.clock_gettime(Process::CLOCK_MONOTONIC) + 5
    observed = false
    while worker.alive? && Process.clock_gettime(Process::CLOCK_MONOTONIC) < deadline
      observed = worker.status == 'sleep'
      break if observed

      Thread.pass
    end
    assert_true observed, 'Ruby threads should run during native SVD'
    solution, report = Alglib.solve_linear([[2]], [4])
    assert_equal [2.0], solution
    assert_equal 1, report.terminationtype

    decomposition, report = worker.value
    assert_true report.success?
    assert_equal size, decomposition.singular_values.size
  ensure
    worker&.join
  end

  def test_native_calls_are_guarded_in_secondary_ractors
    experimental_warning = Warning[:experimental]
    Warning[:experimental] = false
    worker = Ractor.new do
      Alglib::Raw.rmatrixsolve([[2]], [4])
    rescue StandardError => error
      [error.class.name, error.message]
    end
    name, message = worker.respond_to?(:value) ? worker.value : worker.take
    assert_equal 'Ractor::UnsafeError', name
    assert_match(/not main ractor/, message)
  ensure
    Warning[:experimental] = experimental_warning
  end
end
