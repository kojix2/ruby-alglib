# frozen_string_literal: true

require_relative '../test_helper'

class MCMCTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  NORMAL = ->(point) { -0.5 * point.sum { |value| value**2 } }

  def test_seeded_gaussian_sampling_and_report
    first = gaussian_sample
    second = gaussian_sample
    sample, count, report = first

    assert_equal sample, second.first
    assert_kind_of RAW::MCMCReport, report
    assert_equal 3200, count
    assert_equal count, sample.size
    assert_equal count, second[1]
    assert_operator report.nfev, :>, count
    assert_include 0.0..1.0, report.acceptrate
    assert_equal 0.0, report.swapacceptrate
    assert_equal 2, report.autocorrtimes.size
    column = sample.map(&:first)
    mean = column.sum / count
    assert_in_delta 0.0, mean, 0.15
    variance = column.sum { |value| (value - mean)**2 } / count
    assert_in_delta 1.0, variance, 0.18
  end

  def test_single_gaussian_walker_uses_one_evaluation_per_move
    sampler = RAW.mcmccreate1([0], 0.25)
    RAW.mcmcsetalgogaussian(sampler, 1, 5, [[1]], true)
    RAW.mcmcrun(sampler, NORMAL)
    sample, count, report = RAW.mcmcresults(sampler)
    assert_equal 5, count
    assert_equal 5, sample.size
    assert_equal 6, report.nfev
    assert_in_delta NORMAL.call(sample.last.take(1)), sample.last.last, 1e-12
  end

  def test_proposal_algorithms_with_tempering_and_population_prefixes
    builders = {
      mcmcsetalgogoodmanweare: [], mcmcsetalgostretch: [], mcmcsetalgowalk: [2],
      mcmcsetalgode: [1e-4, 0.9], mcmcsetalgodesnooker: [0.9]
    }
    population = [[0, 0, nil], [0.5, -0.5, nil], [-0.5, 0.5, nil], nil]
    builders.each do |method, extra|
      sampler = RAW.mcmccreatefrompopulation(population, 2, 3)
      RAW.mcmcsetseed(sampler, 987)
      RAW.public_send(method, sampler, 8, 16, *extra)
      RAW.mcmcsetladderadaptationrate(sampler, 0.05, 1000)
      if method == :mcmcsetalgowalk
        RAW.mcmcsetsartemperatureladder(sampler, 4.0, 3)
      else
        RAW.mcmcsetfixedtemperatureladder(sampler, [1, 2, 4, nil], 3)
      end
      RAW.mcmcrun(sampler, NORMAL)
      sample, count, report = RAW.mcmcresults(sampler)
      assert_equal 128, count, method
      assert_equal count, sample.length
      assert_include 0.0..1.0, report.swapacceptrate
      assert_in_delta NORMAL.call(sample.last.take(2)), sample.last.last, 1e-12
    end

    sampler = RAW.mcmccreatefrompopulation([[0, 1], [1, 0], nil], nil, 2)
    assert_kind_of RAW::MCMCState, sampler
  end

  def test_stepwise_requests_can_resume_after_invalid_replies
    sampler = RAW.mcmccreate1([1, nil], 0.5, 1)
    RAW.mcmcsetalgode(sampler, 4, 6)
    RAW.mcmcsetxrep(sampler, true)
    assert_false RAW.mcmcrestart(sampler)
    assert_raise(RuntimeError) { RAW.mcmcresults(sampler) }

    request = RAW.mcmciteration(sampler)
    assert_equal :log_likelihood, request.first
    assert_raise(ArgumentError) { RAW.mcmciteration(sampler, Float::NAN) }
    assert_raise(RuntimeError) { RAW.mcmcresults(sampler) }
    assert_raise(RuntimeError) { RAW.mcmcsetseed(sampler, 1) }

    progress_counts = []
    while request
      kind, point = request
      reply = if kind == :log_likelihood
                NORMAL.call(point)
              else
                assert_equal [:progress, [0.0], 0.0], request
                assert_raise(ArgumentError) { RAW.mcmciteration(sampler, 1.0) }
                progress_counts << RAW.mcmcresults(sampler)[1]
                nil
              end
      request = RAW.mcmciteration(sampler, reply)
    end
    assert_equal [0, 4, 8, 12, 16, 20, 24], progress_counts
    assert_nil RAW.mcmciteration(sampler)
  end

  def test_progress_can_request_termination_then_restart_from_current_population
    sampler = RAW.mcmccreate1([0.0], 1.0)
    RAW.mcmcsetalgodesnooker(sampler, 6, 35)
    RAW.mcmcsetxrep(sampler, true)
    calls = 0
    progress = lambda do |point, value|
      assert_equal [0.0], point
      assert_equal 0.0, value
      count = RAW.mcmcresults(sampler)[1]
      calls += 1
      RAW.mcmcrequesttermination(sampler) if count == 12
    end
    RAW.mcmcrun(sampler, NORMAL, progress)
    assert_equal 3, calls
    sample, count, = RAW.mcmcresults(sampler)
    assert_equal 12, count
    buffer = [:stale, :values]
    buffered, buffered_count, = RAW.mcmcresultsbuf(sampler, buffer)
    assert_same buffer, buffered
    assert_equal [sample, count], [buffered, buffered_count]

    assert_true RAW.mcmcrestart(sampler, 5)
    RAW.mcmcsetxrep(sampler, false)
    RAW.mcmcrun(sampler, NORMAL)
    assert_equal 30, RAW.mcmcresults(sampler)[1]
    assert_true RAW.mcmcrestart(sampler)
    RAW.mcmcrun(sampler, NORMAL)
    assert_equal 30, RAW.mcmcresults(sampler)[1]
  end

  def test_callback_failure_leaves_the_evaluation_pending
    sampler = RAW.mcmccreate1([0.0], 1.0)
    RAW.mcmcsetalgostretch(sampler, 4, 5)
    failed_point = nil
    failing_callback = lambda do |point|
      failed_point = point
      raise 'temporary failure'
    end
    assert_raise(RuntimeError) { RAW.mcmcrun(sampler, failing_callback) }
    resumed_point = nil
    RAW.mcmcrun(sampler, lambda do |point|
      resumed_point ||= point
      NORMAL.call(point)
    end)
    assert_equal failed_point, resumed_point
    assert_equal 20, RAW.mcmcresults(sampler)[1]
  end

  private

  def gaussian_sample
    sampler = RAW.mcmccreate1([0, 0], 0.5)
    RAW.mcmcsetscale(sampler, [1.5, 0.8])
    RAW.mcmcsetseed(sampler, 187)
    RAW.mcmcsetalgogaussian(sampler, 8, 400, [[1, 0.2], [Float::NAN, 1]], true)
    RAW.mcmcsetburninlength(sampler, 80)
    RAW.mcmcsetthinningfactor(sampler, 2)
    RAW.mcmcrun(sampler, NORMAL)
    RAW.mcmcresults(sampler)
  end
end
