# frozen_string_literal: true

require_relative 'numo'
require 'ndav/numo/narray'

class MemoryViewTest < Test::Unit::TestCase
  def test_native_readers_do_not_call_numo_to_a
    x = Numo::DFloat[1, 2, 3, 4]
    matrix = Numo::SFloat.new(2, 4).seq.transpose
    expected = Alglib.cov_matrix(matrix.to_a)
    [x, matrix].each do |input|
      def input.to_a = raise('unexpected conversion through Numo#to_a')
    end
    assert_equal 2.5, Alglib.sample_mean(x)
    assert_equal 1.5, Alglib.sample_mean(x, 2)
    assert_equal expected, Alglib.cov_matrix(matrix)
    assert_equal 10, Alglib.fft(x).first.real
    assert_equal 2, Alglib.pca(matrix).variances.size
    assert_true Alglib.svd(matrix).last.success?
    assert_equal [4.0, 5.0, 6.0, 7.0], Alglib.multiply(matrix, [0, 1])
  end

  def test_exporter_and_borrowed_view
    data = Numo::DFloat[1, 2, 3, 4]
    exporter = data.to_ndav
    assert_equal 2.5, Alglib.sample_mean(exporter)
    assert_equal Alglib.fft(data.to_a), Alglib.fft(exporter)
    view = Fiddle::MemoryView.new(data)
    begin
      assert_equal 2.5, Alglib.sample_mean(view)
      assert_raise(ArgumentError) { Alglib.cov_matrix(view) }
      assert_equal 4.0, view[3]
    ensure
      view.release
    end
    assert_raise(ArgumentError) { Alglib.sample_mean(view) }
  end

  def test_reject_unsupported_exported_formats_and_invalid_dimensions
    assert_raise(ArgumentError) { Alglib.sample_mean(Numo::Int32[1, 2].to_ndav) }
    assert_raise(ArgumentError) { Alglib.fft(Numo::DFloat.zeros(2, 2, 2).to_ndav) }
    values = Numo::DFloat[1, 2, Float::NAN]
    assert_equal 1.5, Alglib.sample_mean(values, 2)
    assert_raise(ArgumentError) { Alglib.sample_mean(values, 4) }
    assert_equal 1.0, Alglib.sample_mean(values, 1)
  end
end
