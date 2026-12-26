# frozen_string_literal: true

require_relative '../../test_helper'

class NormEstimatorTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_sparse_norm_estimator_is_reusable_and_seeded
    estimator = RAW.normestimatorcreate(3, 2, 6, 12)
    assert_kind_of RAW::NormEstimatorState, estimator
    assert_raise(RuntimeError) { RAW.normestimatorresults(estimator) }
    RAW.normestimatorsetseed(estimator, 1729)
    matrix = RAW.sparsecreatecrsfromdense([[3, 0], [4, 0], [0, 0]])
    RAW.normestimatorestimatesparse(estimator, matrix)
    first = RAW.normestimatorresults(estimator)
    assert_in_delta 5.0, first, 1e-10
    RAW.normestimatorestimatesparse(estimator, matrix)
    assert_equal first, RAW.normestimatorresults(estimator)

    zero = RAW.sparsecreatecrs(3, 2, [0, 0, 0])
    RAW.normestimatorestimatesparse(estimator, zero)
    assert_in_delta 0.0, RAW.normestimatorresults(estimator), 1e-10
    assert_raise(ArgumentError) { RAW.normestimatorestimatesparse(estimator, RAW.sparsecreate(3, 2)) }
    assert_raise(ArgumentError) { RAW.normestimatorestimatesparse(estimator, RAW.sparsecreatecrsfromdense([[1]])) }
  end
end
