# frozen_string_literal: true

require_relative '../test_helper'

class KNearestNeighborsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_regression_uses_neighbors_and_can_rewrite_query_settings
    builder = RAW.knnbuildercreate
    assert_kind_of RAW::KNNBuilder, builder
    RAW.knnbuildersetdatasetreg(builder, [[0, 2], [2, 4], [4, 8], nil], 1, 1, 3)
    RAW.knnbuildersetnorm(builder, 1)
    model, report = RAW.knnbuilderbuildknnmodel(builder, 1)
    assert_kind_of RAW::KNNModel, model
    assert_kind_of RAW::KNNReport, report
    assert_equal [4.0], model.call([1.9])
    assert_in_delta 4.0, RAW.knnprocess0(model, [1.9]), 1e-12
    assert_equal(-1, RAW.knnclassify(model, [1.9]))
    assert_in_delta 0.0, report.rmserror, 1e-12

    native = RAW.knncreatebuffer(model)
    buffer = [nil, :tail]
    assert_kind_of RAW::KNNBuffer, native
    RAW.knnrewritekeps(model, 3, 0.0)
    assert_same buffer, RAW.knntsprocess(model, native, [1.9], buffer)
    assert_in_delta 14.0 / 3, buffer.first, 1e-12
    assert_equal :tail, buffer.last
    assert_same buffer, RAW.knnprocess(model, [1.9, nil], buffer)
    assert_in_delta 14.0 / 3, buffer.first, 1e-12
    assert_equal :tail, buffer.last

    restored = RAW.knnunserialize(RAW.knnserialize(model))
    assert_equal RAW.knnprocessi(model, [1.9]), RAW.knnprocessi(restored, [1.9])
    assert_raise(ArgumentError) { RAW.knntsprocess(restored, native, [1.9], buffer) }
  end

  def test_classification_probabilities_and_metrics
    builder = RAW.knnbuildercreate
    RAW.knnbuildersetdatasetcls(builder, [[-3, 0], [-1, 0], [1, 1], [3, 1]], 2)
    model, training = RAW.knnbuilderbuildknnmodel(builder, 1)
    assert_equal [1.0, 0.0], RAW.knnprocessi(model, [-1.1])
    assert_equal 1, RAW.knnclassify(model, [2.9])
    assert_in_delta 1.0, RAW.knnprocess0(model, [-1.1]), 1e-12
    assert_in_delta 0.0, training.relclserror, 1e-12

    data = [[-1.1, 0], [2.9, 0]]
    report = RAW.knnallerrors(model, data + [nil], 2)
    assert_in_delta 0.5, report.relclserror, 1e-12
    assert_in_delta Math.sqrt(0.5), report.rmserror, 1e-12
    assert_in_delta 0.5, report.avgerror, 1e-12
    assert_in_delta 0.5, report.avgrelerror, 1e-12
    assert_operator report.avgce, :>, 0.0
    %i[relclserror rmserror avgerror avgrelerror avgce].each do |measure|
      assert_in_delta report.public_send(measure), RAW.public_send("knn#{measure}", model, data), 1e-12
    end
    assert_equal 0.0, RAW.knnrmserror(model, [])
    assert_equal 0.0, RAW.knnallerrors(model, []).rmserror
    assert_raise(ArgumentError) { RAW.knnallerrors(model, [[0, 3]]) }
  end

  def test_multi_output_regression_and_an_empty_builder_model
    builder = RAW.knnbuildercreate
    empty, report = RAW.knnbuilderbuildknnmodel(builder, 2)
    assert_equal [0.0], empty.call([])
    assert_equal 0.0, RAW.knnprocess0(empty, [])
    assert_equal 0.0, report.rmserror

    RAW.knnbuildersetdatasetreg(builder, [[0, 1, 2], [2, 3, 4]], 1, 2)
    model, = RAW.knnbuilderbuildknnmodel(builder, 2, 0.1)
    assert_equal [2.0, 3.0], model.call([1.0])
    assert_equal [0.0], empty.call([])
  end
end
