# frozen_string_literal: true

require_relative '../../test_helper'

class NeuralNetworkEnsembleTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_constructors_and_output_constraints
    (0..2).each do |count|
      layers = [2, *Array.new(count, 3), 2]
      linear = RAW.public_send("mlpecreate#{count}", *layers, 3)
      classifier = RAW.public_send("mlpecreatec#{count}", *layers, 3)
      half_interval = RAW.public_send("mlpecreateb#{count}", *layers, 2.0, -1.0, 3)
      interval = RAW.public_send("mlpecreater#{count}", *layers, -1.0, 3.0, 3)

      assert_kind_of RAW::MLPEnsemble, linear
      assert_equal [2, 2], RAW.mlpeproperties(linear)
      assert_false RAW.mlpeissoftmax(linear)
      assert_true RAW.mlpeissoftmax(classifier)
      assert_in_delta 1.0, classifier.call([1, 2]).sum, 1e-12
      half_interval.call([1, 2]).each { |value| assert_operator value, :<, 2.0 }
      interval.call([1, 2]).each { |value| assert value.between?(-1, 3) }
    end
    assert_raise(ArgumentError) { RAW.mlpecreate0(1, 1, 0) }
  end

  def test_prediction_buffers_and_serialization
    network = RAW.mlpcreatec1(2, 3, 2)
    ensemble = RAW.mlpecreatefromnetwork(network, 3)
    result = RAW.mlpeprocessi(ensemble, [2, -1])
    assert_in_delta 1.0, result.sum, 1e-12
    output = [nil, nil, :tail]
    assert_same output, RAW.mlpeprocess(ensemble, [2, -1, nil], output)
    assert_equal [*result, :tail], output

    data = [[2, -1, 1], [2, -1, 0]]
    assert_in_delta 0.5, RAW.mlperelclserror(ensemble, data), 1e-12
    assert_operator RAW.mlpeavgce(ensemble, data), :>, 0
    assert_operator RAW.mlpermserror(ensemble, data), :>=, 0.5
    assert_in_delta 0.5, RAW.mlpeavgerror(ensemble, data), 1e-12
    assert_in_delta 0.5, RAW.mlpeavgrelerror(ensemble, data), 1e-12
    assert_equal 0.0, RAW.mlpermserror(ensemble, [])

    text = RAW.mlpeserialize(ensemble)
    restored = RAW.mlpeunserialize(text)
    assert_equal result, restored.call([2, -1])
    assert_raise(RuntimeError) { RAW.mlpeunserialize('invalid') }
    RAW.mlperandomize(ensemble)
    assert_not_equal result, ensemble.call([2, -1])
  end
end
