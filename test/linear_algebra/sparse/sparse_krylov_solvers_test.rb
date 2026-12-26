# frozen_string_literal: true

require_relative '../../test_helper'

class SparseKrylovSolversTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_conjugate_gradient_preconditioning_and_reused_state
    matrix = RAW.sparsecreatecrsfromdense([[4, 1, 1], [999, 3, 0], [999, 999, 2]])
    state = RAW.lincgcreate(3)
    assert_kind_of RAW::LinCGState, state
    assert_raise(RuntimeError) { RAW.lincgresults(state) }
    RAW.lincgsetstartingpoint(state, [0, 0, 0])
    RAW.lincgsetcond(state, 1e-12, 100)
    RAW.lincgsetrestartfreq(state, 3)
    RAW.lincgsetrupdatefreq(state, 4)
    RAW.lincgsetxrep(state, true)
    RAW.lincgsetprecunit(state)
    RAW.lincgsolvesparse(state, matrix, true, [12, 5, 8])
    x, report = RAW.lincgresults(state)
    assert_kind_of RAW::LinCGReport, report
    assert_success report
    assert_operator report.r2, :>=, 0.0
    assert_vector [2, 1, 3], x

    RAW.lincgsetprecdiag(state)
    RAW.lincgsolvesparse(state, matrix, true, [5, 4, 1])
    x, report = RAW.lincgresults(state)
    assert_success report
    assert_vector [1, 1, 0], x
    assert_raise(ArgumentError) { RAW.lincgsolvesparse(state, RAW.sparsecreatecrsfromdense([[1]]), true, [1, 2, 3]) }
    partial = RAW.sparsecreatecrs(3, 3, [1, 1, 1])
    assert_raise(RuntimeError) { RAW.lincgsolvesparse(state, partial, true, [1, 2, 3]) }
  end

  def test_lsqr_handles_rectangular_systems_and_resizes_its_buffer
    matrix = RAW.sparsecreatecrsfromdense([[1, 0], [0, 1], [1, 1]])
    state = RAW.linlsqrcreate(3, 2)
    assert_kind_of RAW::LinLSQRState, state
    assert_equal 0, RAW.linlsqrpeekiterationscount(state)
    assert_raise(RuntimeError) { RAW.linlsqrresults(state) }
    RAW.linlsqrsetprecdiag(state)
    RAW.linlsqrsetcond(state, 1e-12, 1e-12, 60)
    RAW.linlsqrsetxrep(state, true)
    RAW.linlsqrsolvesparse(state, matrix, [2, 3, 5])
    values, report = RAW.linlsqrresults(state)
    assert_kind_of RAW::LinLSQRReport, report
    assert_success report
    assert_equal report.iterationscount, RAW.linlsqrpeekiterationscount(state)
    assert_vector [2, 3], values

    # The same workspace can be used for a differently sized problem.
    RAW.linlsqrcreatebuf(3, 1, state)
    assert_raise(RuntimeError) { RAW.linlsqrresults(state) }
    assert_raise(ArgumentError) { RAW.linlsqrsolvesparse(state, matrix, [2, 3, 5]) }
    RAW.linlsqrsetprecunit(state)
    RAW.linlsqrsetlambdai(state, 1.0)
    reg = RAW.sparsecreatecrsfromdense([[1], [1], [0]])
    RAW.linlsqrsolvesparse(state, reg, [3, 3, 1])
    values, report = RAW.linlsqrresults(state)
    assert_success report
    assert_vector [2], values
  end

  def test_another_ruby_thread_can_observe_and_terminate_an_lsqr_solve
    size = 4_000
    matrix = RAW.sparsecreatecrs(size, size, Array.new(size, 1))
    size.times { |i| matrix[i, i] = 10.0**(5.0 * i / size) }
    state = RAW.linlsqrcreate(size, size)
    RAW.linlsqrsetprecunit(state)
    RAW.linlsqrsetcond(state, 0.0, 0.0, 10_000)
    worker = Thread.new { RAW.linlsqrsolvesparse(state, matrix, Array.new(size, 1.0)) }

    deadline = Process.clock_gettime(Process::CLOCK_MONOTONIC) + 5
    while worker.alive? && RAW.linlsqrpeekiterationscount(state).zero? &&
          Process.clock_gettime(Process::CLOCK_MONOTONIC) < deadline
      Thread.pass
    end
    observed = Array.new(10) { RAW.linlsqrpeekiterationscount(state) }
    assert_operator observed.first, :>, 0
    assert_equal observed.sort, observed
    assert_raise(RuntimeError) { RAW.linlsqrresults(state) }
    assert_raise(RuntimeError) { RAW.linlsqrsetprecdiag(state) }
    RAW.linlsqrrequesttermination(state)
    worker.value
    values, report = RAW.linlsqrresults(state)
    assert_equal 8, report.terminationtype
    assert_equal size, values.size
    assert_operator report.iterationscount, :>=, observed.last
  ensure
    if worker&.alive?
      RAW.linlsqrrequesttermination(state)
      worker.join
    end
  end

  def test_lsqr_releases_the_busy_state_after_a_native_exception
    matrix = RAW.sparsecreatecrsfromdense([[2]])
    state = RAW.linlsqrcreate(1, 1)
    assert_raise(RuntimeError) { RAW.linlsqrsolvesparse(state, matrix, [Float::NAN]) }
    RAW.linlsqrsolvesparse(state, matrix, [4])
    solution, report = RAW.linlsqrresults(state)
    assert_vector [2], solution
    assert_operator report.terminationtype, :>, 0
  end

  def test_lsqr_rejects_resize_during_ruby_number_conversion
    matrix = RAW.sparsecreatecrsfromdense([[2]])
    state = RAW.linlsqrcreate(1, 1)
    convert = lambda do
      assert_raise(RuntimeError) { RAW.linlsqrcreatebuf(2, 2, state) }
      4.0
    end
    value = Class.new(Numeric) { define_method(:to_f) { convert.call } }.new
    RAW.linlsqrsolvesparse(state, matrix, [value])
    solution, report = RAW.linlsqrresults(state)
    assert_vector [2], solution
    assert_operator report.terminationtype, :>, 0
  end

  def test_an_interrupted_native_solve_releases_the_state_without_publishing_results
    size = 4_000
    matrix = RAW.sparsecreatecrs(size, size, Array.new(size, 1))
    size.times { |i| matrix[i, i] = 10.0**(5.0 * i / size) }
    state = RAW.linlsqrcreate(size, size)
    zero_rhs = Array.new(size, 0.0)
    RAW.linlsqrsolvesparse(state, matrix, zero_rhs)
    assert_equal zero_rhs, RAW.linlsqrresults(state).first

    RAW.linlsqrsetprecunit(state)
    RAW.linlsqrsetcond(state, 0.0, 0.0, 10_000)
    interruption = RuntimeError.new('interrupt native solve')
    worker = Thread.new do
      RAW.linlsqrsolvesparse(state, matrix, Array.new(size, 1.0))
    rescue RuntimeError => error
      error
    end

    deadline = Process.clock_gettime(Process::CLOCK_MONOTONIC) + 5
    while worker.alive? && RAW.linlsqrpeekiterationscount(state).zero? &&
          Process.clock_gettime(Process::CLOCK_MONOTONIC) < deadline
      Thread.pass
    end
    assert_operator RAW.linlsqrpeekiterationscount(state), :>, 0
    worker.raise(interruption)
    RAW.linlsqrrequesttermination(state)
    assert_same interruption, worker.value
    assert_raise(RuntimeError) { RAW.linlsqrresults(state) }

    RAW.linlsqrsolvesparse(state, matrix, zero_rhs)
    assert_equal zero_rhs, RAW.linlsqrresults(state).first
  ensure
    if worker&.alive?
      RAW.linlsqrrequesttermination(state)
      worker.join
    end
  end

  private

  def assert_success(report)
    assert_operator report.terminationtype, :>, 0
    assert_operator report.iterationscount, :>, 0
    assert_operator report.nmv, :>, 0
  end

  def assert_vector(expected, actual)
    assert_equal expected.size, actual.size
    expected.zip(actual).each { |a, b| assert_in_delta a, b, 1e-8 }
  end
end
