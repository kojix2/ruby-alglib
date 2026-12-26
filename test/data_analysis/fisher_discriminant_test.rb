# frozen_string_literal: true

require_relative '../test_helper'

class FisherDiscriminantTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_first_discriminant_separates_labels_along_the_informative_feature
    data = [[-3, -1, 0], [-3, 1, 0], [-2, -1, 0], [-2, 1, 0],
            [2, -1, 1], [2, 1, 1], [3, -1, 1], [3, 1, 1]]
    direction = RAW.fisherlda(data, 2)
    assert_equal 2, direction.length
    assert_in_delta 1.0, direction.first.abs, 1e-10
    assert_in_delta 0.0, direction.last, 1e-10
    basis = RAW.fisherldan(data, 2)
    assert_equal [2, 2], basis.map(&:length)
    assert_equal direction, basis.map(&:first)
    assert_in_delta 1.0, basis[1][1].abs, 1e-10
  end

  def test_sparse_labels_and_fractional_labels_preserve_the_discriminant
    data = [[-3, -1, 0.1, nil], [-3, 1, 0.1, nil], [-2, -1, 0.1, nil], [-2, 1, 0.1, nil],
            [2, -1, 3.9, nil], [2, 1, 3.9, nil], [3, -1, 3.9, nil], [3, 1, 3.9, nil], nil]
    direction = RAW.fisherlda(data, 6, 8, 2)
    assert_in_delta 1.0, direction[0].abs, 1e-10
    assert_in_delta 0.0, direction[1], 1e-10
  end

  def test_degenerate_data_and_invalid_labels
    assert_equal [[1.0, 0.0], [0.0, 1.0]], RAW.fisherldan([], 2, 0, 2)
    assert_equal [1.0, 0.0], RAW.fisherlda([[1, 2, 0], [3, 4, 0]], 2)
    assert_raise(ArgumentError) { RAW.fisherlda([[1, 2, Float::NAN]], 2) }
    assert_raise(ArgumentError) { RAW.fisherlda([[1, 2, 2]], 2) }
    assert_raise(ArgumentError) { RAW.fisherlda([[Float::INFINITY, 2, 0]], 2) }
  end
end
