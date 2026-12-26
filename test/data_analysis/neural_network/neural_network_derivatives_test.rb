# frozen_string_literal: true

require_relative '../../test_helper'

class NeuralNetworkDerivativesTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_gradients_and_hessian_of_linear_network
    network = RAW.mlpcreate0(1, 1)
    RAW.mlpsetweight(network, 0, 0, 1, 0, 2)
    RAW.mlpsetneuroninfo(network, 1, 0, 0, 0)
    samples = [[2, 3], [3, 7]]
    sparse = RAW.sparsecreatecrsfromdense(samples)

    %i[mlpgrad mlpgradn].each do |method|
      assert_gradient 0.5, [2, -1], RAW.public_send(method, network, [2], [3])
    end
    %i[mlpgradbatch mlpgradnbatch].each do |method|
      assert_gradient 1, [-1, 0], RAW.public_send(method, network, samples + [nil], 2)
    end
    assert_gradient 1, [-1, 0], RAW.mlpgradbatchsparse(network, sparse)
    assert_gradient 0.5, [2, -1], RAW.mlpgradbatchsubset(network, samples, [0])
    assert_gradient 0.5, [2, -1], RAW.mlpgradbatchsparsesubset(network, sparse, [0])
    assert_gradient 0, [0, 0], RAW.mlpgradbatchsubset(network, samples, [])
    assert_raise(ArgumentError) { RAW.mlpgradbatchsubset(network, samples, [2]) }
    assert_raise(ArgumentError) { RAW.mlpgradbatch(network, [[0, Float::NAN]]) }

    %i[mlphessianbatch mlphessiannbatch].each do |method|
      loss, gradient, hessian = RAW.public_send(method, network, samples)
      assert_gradient 1, [-1, 0], [loss, gradient]
      [[13, -5], [-5, 2]].zip(hessian).each do |expected, actual|
        expected.zip(actual).each { |a, b| assert_in_delta a, b, 1e-10 }
      end
    end
  end

  private

  def assert_gradient(loss, gradient, actual)
    assert_in_delta loss, actual[0], 1e-10
    assert_equal gradient.size, actual[1].size
    gradient.zip(actual[1]).each { |a, b| assert_in_delta a, b, 1e-10 }
  end
end
