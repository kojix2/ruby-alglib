# frozen_string_literal: true

require_relative '../test_helper'
require 'numo/narray/alt'

# Run once with Numo alone and again with the optional MemoryView bridge.
class NumoTest < Test::Unit::TestCase
  def test_solve_and_multiply_preserve_shapes_and_reports
    a = Numo::DFloat[[3, 1], [1, 2]]
    b = Numo::DFloat[9, 8]
    assert_equal [2.0, 3.0], Alglib.solve_linear(a, b).first
    solution, report = Alglib.solve_linear(a, b, output: :numo)
    assert_instance_of Numo::DFloat, solution
    assert_equal 1, report.terminationtype
    assert_equal [9.0, 8.0], Alglib.multiply(a, solution)
    rhs = Numo::SFloat[[9, 18], [8, 16]]
    x, = Alglib.solve_linear(a.to_a, rhs, output: :numo)
    assert_equal [[2.0, 4.0], [3.0, 6.0]], x.to_a
    assert_equal rhs.to_a, Alglib.multiply(a, x, output: :numo).to_a
    x[0, 0] = 100
    assert_equal [[3, 1], [1, 2]], a.to_a
    assert_equal [[9, 18], [8, 16]], rhs.to_a
    failed, report = Alglib.solve_linear(Numo::DFloat.zeros(2, 2), b, output: :numo)
    assert_nil failed
    assert_operator report.terminationtype, :<, 0
  end

  def test_fft_round_trip_and_complex_fallback
    signal = Numo::DFloat[1, 2, 3, 4]
    frequencies = Alglib.fft(signal, output: :numo)
    assert_instance_of Numo::DComplex, frequencies
    assert_equal Alglib.fft(signal.to_a), frequencies.to_a
    complex = Numo::DComplex.cast(signal)
    assert_equal Alglib.fft(complex.to_a), Alglib.fft(complex)
    recovered = Alglib.inverse_real_fft(frequencies, output: :numo)
    assert_instance_of Numo::DFloat, recovered
    assert_equal signal.to_a, recovered.to_a.map(&:round)
    assert_equal signal.to_a, Alglib.ifft(frequencies, output: :numo).to_a.map { |z| z.real.round }
    assert_equal [1, 3, 5, 7, 4], Alglib.convolve(signal, [1, 1], output: :numo).to_a.map(&:round)
    assert_equal [1, 2, 3, 4], signal.to_a
  end

  def test_decomposition_outputs_and_mixed_inputs
    x = Numo::DFloat[[1, 2], [2, 4], [3, 6]]
    pca = Alglib.pca(x, output: :numo)
    assert_instance_of Numo::DFloat, pca.components
    assert_equal [2, 2], pca.components.shape
    assert_equal Alglib.pca(x.to_a).variances, pca.variances.to_a
    svd, report = Alglib.svd(x, output: :numo)
    assert_true report.success?
    assert_equal [3, 2], svd.u.shape
    assert_equal [2], svd.singular_values.shape
    assert_equal [2, 2], svd.vt.shape
    solution, = Alglib.least_squares(x, [5, 10, 15], output: :numo)
    assert_equal [5, 10, 15], Alglib.multiply(x, solution).map(&:round)
  end

  def test_matrix_statistics_and_filters_can_return_numo
    x = Numo::DFloat.new(5, 2).seq
    %i[cov_matrix pearson_corr_matrix spearman_corr_matrix].each do |stat|
      result = Alglib.public_send(stat, x, 4, 2, output: :numo)
      assert_instance_of Numo::DFloat, result
      assert_equal Alglib.public_send(stat, x.to_a, 4, 2), result.to_a
      cross = :"#{stat}2"
      assert_equal Alglib.public_send(cross, x.to_a, x.to_a), Alglib.public_send(cross, x, x, output: :numo).to_a
    end
    assert_equal Alglib.cov_matrix(x.to_a), Alglib.cov_matrix(values: x, output: :numo).to_a
    assert_instance_of Numo::DFloat, Alglib.moving_average(x[true, 0], window: 2, output: :numo)
    assert_instance_of Numo::DFloat, Alglib.exponential_moving_average(x[true, 1], alpha: 0.5, output: :numo)
  end

  def test_non_contiguous_inputs_and_native_order
    a = Numo::DFloat.new(4, 3).seq
    [a, a.transpose, a[true, [2, 0]], a.reverse, a[1..2, true], a[true, 1..2]].each do |view|
      assert_equal Alglib.cov_matrix(view.to_a), Alglib.cov_matrix(view)
      assert_equal Alglib.gram_matrix(view.to_a), Alglib.gram_matrix(view)
    end
    assert_equal 2.0, Alglib.sample_mean(Numo::DFloat[1, 2, 3].swap_byte)
    assert_equal 2.0, Alglib.sample_mean(Numo::Int32[1, 2, 3])
    assert_equal 1.5, Alglib.sample_mean(Numo::SFloat[1, 2, 100], 2)
    assert_equal 3.5, Alglib.sample_mean(Numo::DFloat[1, 2, 3, 4].reverse, 2)
  end

  def test_statistics_smoothing_and_input_validation
    v = Numo::DFloat[1, 2, 4, 5]
    assert_equal Alglib.sample_moments(v.to_a), Alglib.sample_moments(v)
    assert_equal Alglib.student_test_1(v.to_a, 2), Alglib.student_test_1(v, 2)
    assert_in_delta 1.0, Alglib.pearson_corr2(v, v.to_a), DELTA
    assert_equal Alglib.moving_average(v.to_a, window: 2), Alglib.moving_average(v, window: 2)
    assert_equal Alglib.rank_data([v.to_a]), Alglib.rank_data(v.reshape(1, 4))
    assert_raise(ArgumentError) { Alglib.sample_mean(v, 5) }
    assert_raise(ArgumentError) { Alglib.sample_mean(v, -1) }
    assert_raise(ArgumentError) { Alglib.svd(v) }
    assert_raise(ArgumentError) { Alglib.fft(Numo::DFloat[[1, 2]]) }
    assert_raise(ArgumentError) { Alglib.fft(Numo::DFloat[Float::INFINITY]) }
    assert_raise(ArgumentError) { Alglib.pca(Numo::DFloat[[Float::NAN]]) }
    assert_raise(ArgumentError) { Alglib.solve_linear([[1]], v) }
    assert_raise(ArgumentError) { Alglib.multiply([[1]], Numo::DFloat.cast(1)) }
  end
end
