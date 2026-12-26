# frozen_string_literal: true

require_relative '../../test_helper'

class NeuralNetworkEnsembleTrainingTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  DATA = (-12..12).map { |x| [x, 0.3 * x + 2] }.freeze

  def test_bagging_and_early_stopping
    ensemble = RAW.mlpecreate0(1, 1, 3)
    status, report, oob = RAW.mlpebagginglm(ensemble, DATA)
    assert_equal 2, status
    assert_operator report.nhess, :>, 0
    assert_kind_of RAW::MLPCVReport, oob
    assert_operator oob.rmserror, :<, 0.01
    assert_in_delta 2.6, ensemble.call([2]).first, 0.01

    status, report, oob = RAW.mlpebagginglbfgs(ensemble, DATA, 0.001, 1, 1e-8, 50)
    assert_equal 2, status
    assert_operator report.ngrad, :>, 0
    assert_operator oob.rmserror, :<, 0.01
    assert_in_delta 2.6, ensemble.call([2]).first, 0.01

    status, report = RAW.mlpetraines(ensemble, DATA)
    assert_equal 6, status
    assert_operator report.ngrad, :>, 0
    assert_in_delta 2.6, ensemble.call([2]).first, 0.02
  end

  def test_ensemble_training_via_trainer
    trainer = RAW.mlpcreatetrainer(1, 1)
    RAW.mlpsetdataset(trainer, DATA)
    RAW.mlpsetdecay(trainer, 0.0)
    RAW.mlpsetcond(trainer, 1e-8, 50)
    ensemble = RAW.mlpecreate0(1, 1, 3)
    report = RAW.mlptrainensemblees(trainer, ensemble)
    assert_kind_of RAW::MLPReport, report
    assert_operator report.ngrad, :>, 0
    assert_in_delta 2.6, ensemble.call([2]).first, 0.02
  end
end
