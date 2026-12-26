# frozen_string_literal: true

require_relative '../../test_helper'

class NeuralNetworkTrainerTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  REGRESSION = (-4..4).map { |x| [x, 2 * x + 1] }.freeze

  def test_dense_regression_cross_validation_and_stepped_training
    trainer = RAW.mlpcreatetrainer(1, 1)
    assert_kind_of RAW::MLPTrainer, trainer
    RAW.mlpsetdataset(trainer, REGRESSION + [nil], REGRESSION.length)
    RAW.mlpsetalgobatch(trainer)
    RAW.mlpsetdecay(trainer, 0.0)
    RAW.mlpsetcond(trainer, 1e-8, 30)

    model = RAW.mlpcreate0(1, 1)
    RAW.mlpsetweight(model, 0, 0, 1, 0, 0.0)
    RAW.mlpsetneuroninfo(model, 1, 0, 0, 0)
    assert_raise(RuntimeError) { RAW.mlpcontinuetraining(trainer, model) }
    RAW.mlpstarttraining(trainer, model, false)
    assert_raise(ArgumentError) { RAW.mlpcontinuetraining(trainer, RAW.mlpcreate1(1, 2, 1)) }

    updates = 0
    while RAW.mlpcontinuetraining(trainer, model)
      updates += 1
      assert_operator updates, :<=, 30
    end
    assert_operator updates, :>, 0
    assert_false RAW.mlpcontinuetraining(trainer, model)
    assert_in_delta 6.0, model.call([2.5]).first, 1e-6

    model = RAW.mlpcreate0(1, 1)
    report = RAW.mlptrainnetwork(trainer, model)
    assert_kind_of RAW::MLPReport, report
    assert_in_delta 6.0, model.call([2.5]).first, 1e-6
    assert_operator report.ngrad, :>, 0
    assert_in_delta 0.0, report.rmserror, 1e-6
    assert_in_delta 0.0, report.avgerror, 1e-6
    assert_in_delta 0.0, report.avgrelerror, 1e-6
    assert_equal 0.0, report.avgce
    assert_equal 0.0, report.relclserror
    assert_equal 0, report.nhess
    assert_equal 0, report.ncholesky
    assert_in_delta 0.0, RAW.mlpkfoldcv(trainer, model, 3).rmserror, 1e-6
  end

  def test_sparse_classifier
    trainer = RAW.mlpcreatetrainercls(1, 2)
    network = RAW.mlpcreatec0(1, 2)
    data = (-5..5).map { |x| [x, x.positive? ? 1 : 0] }
    sparse = RAW.sparsecreatecrsfromdense(data)
    RAW.mlpsetsparsedataset(trainer, sparse)
    RAW.mlpsetcond(trainer, 1e-7, 60)
    report = RAW.mlptrainnetwork(trainer, network, 1)
    assert_equal 0.0, report.relclserror
    assert_operator network.call([4]).last, :>, 0.9
    assert_operator network.call([-4]).first, :>, 0.9
    bad_labels = RAW.sparsecreatecrsfromdense([[1, 4]])
    assert_raise(ArgumentError) { RAW.mlpsetsparsedataset(trainer, bad_labels) }
  end
end
