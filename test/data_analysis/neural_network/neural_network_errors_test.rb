# frozen_string_literal: true

require_relative '../../test_helper'

class NeuralNetworkErrorsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_dense_and_sparse_classification_metrics
    network = RAW.mlpcreatec0(1, 2)
    RAW.mlpsetweight(network, 0, 0, 1, 0, 0)
    RAW.mlpsetneuroninfo(network, 1, 0, 0, 0)
    samples = [[-1, 0], [1, 1]]
    sparse = RAW.sparsecreatecrsfromdense(samples)

    assert_equal 1, RAW.mlpclserror(network, samples)
    assert_in_delta 0.5, RAW.mlperror(network, samples), 1e-9
    assert_in_delta 0.5, RAW.mlperrorsparse(network, sparse), 1e-9
    assert_in_delta 2 * Math.log(2), RAW.mlperrorn(network, samples), 1e-9
    assert_in_delta 0.25, RAW.mlperrorsubset(network, samples, [1]), 1e-9
    assert_in_delta 0.25, RAW.mlperrorsparsesubset(network, sparse, [1]), 1e-9
    assert_equal 0.0, RAW.mlperrorsubset(network, samples, [])
    assert_equal 0.0, RAW.mlperror(network, [])
    assert_raise(ArgumentError) { RAW.mlperrorsparsesubset(network, sparse, [-1]) }
    assert_raise(ArgumentError) { RAW.mlperror(network, [[0, 2]]) }

    report = RAW.mlpallerrorssubset(network, samples + [nil], nil, 2)
    sparse_report = RAW.mlpallerrorssparsesubset(network, sparse, [0, 1])
    assert_kind_of RAW::ModelErrors, report
    { relclserror: 0.5, avgce: 1.0, rmserror: 0.5, avgerror: 0.5, avgrelerror: 0.5 }.each do |metric, expected|
      assert_in_delta expected, report.public_send(metric), 1e-8
      assert_in_delta expected, sparse_report.public_send(metric), 1e-8
      assert_in_delta expected, RAW.public_send("mlp#{metric}", network, samples), 1e-8
      assert_in_delta expected, RAW.public_send("mlp#{metric}sparse", network, sparse), 1e-8
    end
  end
end
