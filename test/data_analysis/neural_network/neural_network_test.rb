# frozen_string_literal: true

require_relative '../../test_helper'

class NeuralNetworkTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_regression_and_classification_constructors
    (0..2).each do |hidden_count|
      layers = [2, *Array.new(hidden_count, 3), 2]
      linear = RAW.public_send("mlpcreate#{hidden_count}", *layers)
      classifier = RAW.public_send("mlpcreatec#{hidden_count}", *layers)
      half_interval = RAW.public_send("mlpcreateb#{hidden_count}", *layers, 2.0, -1.0)
      interval = RAW.public_send("mlpcreater#{hidden_count}", *layers, -1.0, 3.0)

      assert_kind_of RAW::MultilayerPerceptron, linear
      assert_equal layers, layers.each_index.map { |i| RAW.mlpgetlayersize(linear, i) }
      assert_equal layers.size, RAW.mlpgetlayerscount(linear)
      assert_equal [2, 2, RAW.mlpgetweightscount(linear)], RAW.mlpproperties(linear)
      assert_equal 2, RAW.mlpgetinputscount(linear)
      assert_equal 2, RAW.mlpgetoutputscount(linear)
      assert_false RAW.mlpissoftmax(linear)
      assert_true RAW.mlpissoftmax(classifier)
      assert_in_delta 1.0, classifier.call([0, 0]).sum, 1e-10
      half_interval.call([1, 2]).each { |value| assert_operator value, :<, 2.0 }
      interval.call([1, 2]).each { |value| assert value.between?(-1, 3) }
    end

    assert_raise(ArgumentError) { RAW.mlpcreate0(0, 1) }
    assert_raise(RangeError) { RAW.mlpcreate0(1 << 53, 1 << 53) }
    assert_raise(ArgumentError) { RAW.mlpcreateb0(1, 1, Float::INFINITY, 1) }
  end

  def test_parameter_access_and_independent_copy
    network = RAW.mlpcreate0(1, 1)
    RAW.mlpsetneuroninfo(network, 1, 0, 0, 5.0)
    RAW.mlpsetweight(network, 0, 0, 1, 0, 4.0)
    RAW.mlpsetinputscaling(network, 0, 10.0, 2.0)
    RAW.mlpsetoutputscaling(network, 0, 7.0, 3.0)
    assert_equal [0, 5.0], RAW.mlpgetneuroninfo(network, 1, 0)
    assert_equal [0, 0.0], RAW.mlpgetneuroninfo(network, 0, 0)
    assert_equal 4.0, RAW.mlpgetweight(network, 0, 0, 1, 0)
    assert_equal 0.0, RAW.mlpgetweight(network, 1, 0, 0, 0)
    assert_equal [10.0, 2.0], RAW.mlpgetinputscaling(network, 0)
    assert_equal [7.0, 3.0], RAW.mlpgetoutputscaling(network, 0)
    assert_equal [16.0], network.call([14])
    assert_raise(RuntimeError) { RAW.mlpsetneuroninfo(network, 1, 0, -2, 0.0) }
    assert_equal [16.0], network.call([14])

    out = [nil, :tail]
    assert_same out, RAW.mlpprocess(network, [14, nil], out)
    assert_equal [16.0, :tail], out
    copy = RAW.mlpcopy(network)
    RAW.mlpsetweight(copy, 0, 0, 1, 0, 2.0)
    assert_equal [16.0], RAW.mlpprocessi(network, [14])
    assert_equal [4.0], RAW.mlpprocessi(copy, [14])
    RAW.mlpcopytunableparameters(copy, network)
    assert_equal [4.0], network.call([14])

    serialized = RAW.mlpserialize(network)
    assert_equal [4.0], RAW.mlpunserialize(serialized).call([14])
    assert_raise(RuntimeError) { RAW.mlpunserialize('invalid') }
    previous_weight = RAW.mlpgetweight(network, 0, 0, 1, 0)
    RAW.mlprandomize(network)
    assert_not_equal previous_weight, RAW.mlpgetweight(network, 0, 0, 1, 0)
    RAW.mlprandomizefull(network)
    assert network.call([14]).all?(&:finite?)
  end

  def test_preprocessor_and_activation_derivatives
    network = RAW.mlpcreate0(1, 1)
    RAW.mlpinitpreprocessor(network, [[-2, -3], [2, 7], nil], 2)
    assert_equal [0.0, 2.0], RAW.mlpgetinputscaling(network, 0)
    assert_equal [2.0, 5.0], RAW.mlpgetoutputscaling(network, 0)
    assert_raise(ArgumentError) { RAW.mlpinitpreprocessor(network, []) }

    assert_equal [1.25, 1.0, 0.0], RAW.mlpactivationfunction(1.25, 0)
    value, derivative, second = RAW.mlpactivationfunction(0.5, 1)
    assert_in_delta Math.tanh(0.5), value, 1e-12
    assert_in_delta 1 - value**2, derivative, 1e-12
    assert_in_delta(-2 * value * derivative, second, 1e-12)
  end
end
