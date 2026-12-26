# frozen_string_literal: true

require_relative '../../test_helper'

class NeuralNetworkTrainingTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  DATA = (-4..4).map { |x| [x, 0.5 * x + 2] }.freeze

  def test_legacy_levenberg_marquardt_lbfgs_and_early_stopping
    model = RAW.mlpcreate0(1, 1)
    status, report = RAW.mlptrainlm(model, DATA)
    assert_equal 2, status
    assert_kind_of RAW::MLPReport, report
    assert_operator report.nhess, :>, 0
    assert_in_delta 3.0, model.call([2]).first, 1e-3

    model = RAW.mlpcreate0(1, 1)
    status, report = RAW.mlptrainlbfgs(model, DATA, 0.001, 1, 1e-8, 50)
    assert_equal 2, status
    assert_operator report.ngrad, :>, 0
    assert_in_delta 3.0, model.call([2]).first, 1e-3
    assert_equal(-8, RAW.mlptrainlbfgs(model, DATA, 0.001, 1, 0, 0).first)

    model = RAW.mlpcreate0(1, 1)
    status, report = RAW.mlptraines(model, DATA, [[-2.5, 0.75], [2.5, 3.25]], 0.001, -1)
    assert_operator status, :>, 0
    assert_operator report.ngrad, :>, 0
    assert_in_delta 3.0, model.call([2]).first, 1e-3

    classifier = RAW.mlpcreatec0(1, 2)
    assert_equal(-2, RAW.mlptrainlm(classifier, [[1, 1e30]]).first)
    assert_equal(-1, RAW.mlptrainlm(model, []).first)
  end

  def test_legacy_cross_validation_preserves_parameters
    model = RAW.mlpcreate0(1, 1)
    original = RAW.mlpserialize(model)
    status, report, validation = RAW.mlpkfoldcvlm(model, DATA, 3)
    assert_equal 1, status
    assert_kind_of RAW::MLPCVReport, validation
    assert_operator report.nhess, :>, 0
    assert_in_delta 0.0, validation.rmserror, 1e-3
    assert_in_delta 0.0, validation.avgerror, 1e-3
    assert_in_delta 0.0, validation.avgrelerror, 1e-3
    assert_equal 0.0, validation.relclserror
    assert_equal 0.0, validation.avgce

    status, report, validation = RAW.mlpkfoldcvlbfgs(model, DATA, 3, 0.001, 1, 1e-8, 50)
    assert_equal 1, status
    assert_operator report.ngrad, :>, 0
    assert_in_delta 0.0, validation.rmserror, 1e-3
    assert_equal original, RAW.mlpserialize(model)
  end
end
