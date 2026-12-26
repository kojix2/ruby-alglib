# frozen_string_literal: true

require_relative '../../test_helper'

class DecisionForestTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  CLASSIFICATION = (-32...32).map { |x| [x, x.negative? ? 0 : 1] }.freeze

  def test_classification_inference_metrics_and_serialization
    builder = RAW.dfbuildercreate
    assert_kind_of RAW::DecisionForestBuilder, builder
    assert_equal 0.0, RAW.dfbuilderpeekprogress(builder)
    RAW.dfbuildersetdataset(builder, CLASSIFICATION + [nil], 2, 1, CLASSIFICATION.length)
    RAW.dfbuildersetseed(builder, 284)
    RAW.dfbuildersetrdfalgo(builder, 0)
    RAW.dfbuildersetrdfsplitstrength(builder, 2)
    RAW.dfbuildersetrndvars(builder, 1)
    RAW.dfbuildersetsubsampleratio(builder, 0.8)
    RAW.dfbuildersetimportancetrngini(builder)

    model, report = RAW.dfbuilderbuildrandomforest(builder, 31)
    assert_kind_of RAW::DecisionForest, model
    assert_kind_of RAW::DFReport, report
    assert_equal 1.0, RAW.dfbuildergetprogress(builder)
    assert_equal 1.0, RAW.dfbuilderpeekprogress(builder)
    assert_equal [0], report.topvars
    assert_operator report.varimportances.first, :>, 0.0

    assert_equal [1.0, 0.0], model.call([-30])
    assert_equal [0.0, 1.0], RAW.dfprocessi(model, [30])
    assert_equal 1, RAW.dfclassify(model, [29])
    assert_equal 1.0, RAW.dfprocess0(model, [-30])
    assert_operator report.relclserror, :<, 0.05
    probabilities = CLASSIFICATION.map { |x, label| model.call([x])[label] }
    errors = probabilities.map { |probability| 1.0 - probability }
    expected = {
      relclserror: CLASSIFICATION.count { |x, label| RAW.dfclassify(model, [x]) != label }.fdiv(errors.length),
      avgce: -probabilities.sum { |probability| Math.log(probability) }.fdiv(errors.length),
      rmserror: Math.sqrt(errors.sum { |error| error**2 }.fdiv(errors.length)),
      avgerror: errors.sum.fdiv(errors.length),
      avgrelerror: errors.sum.fdiv(errors.length)
    }
    expected.each do |metric, value|
      assert_in_delta value, RAW.public_send("df#{metric}", model, CLASSIFICATION), 1e-10
      assert_operator report.public_send(metric), :>=, 0.0
      assert_operator report.public_send("oob#{metric}"), :>=, 0.0
    end
    assert_equal 0.0, RAW.dfrmserror(model, [])
    assert_raise(ArgumentError) { RAW.dfavgce(model, [[0, 2]]) }

    buffer = RAW.dfcreatebuffer(model)
    assert_kind_of RAW::DecisionForestBuffer, buffer
    output = [nil, nil, :tail]
    assert_same output, RAW.dftsprocess(model, buffer, [-30], output)
    assert_equal [1.0, 0.0, :tail], output
    assert_same output, RAW.dfprocess(model, [30, nil], output)
    assert_equal [0.0, 1.0, :tail], output

    text = RAW.dfserialize(model)
    restored = RAW.dfunserialize(text)
    assert_equal [1.0, 0.0], restored.call([-30])
    assert_raise(ArgumentError) { RAW.dftsprocess(restored, buffer, [-30]) }
    assert_raise(RuntimeError) { RAW.dfunserialize('invalid') }
    broken_tree = text.split
    broken_tree[7] = broken_tree[1] # A zero-length first tree.
    assert_raise(ArgumentError) { RAW.dfunserialize(broken_tree.join(' ')) }

    assert_operator RAW.dfbinarycompression(model), :>, 1.0
    assert_equal [0.0, 1.0], RAW.dftsprocess(model, buffer, [30])
    compressed = RAW.dfunserialize(RAW.dfserialize(model))
    assert_equal [1.0, 0.0], compressed.call([-30])
    assert_equal [0.0, 1.0], compressed.call([30])
  end

  def test_regression_importance_and_an_empty_builder
    builder = RAW.dfbuildercreate
    empty, report = RAW.dfbuilderbuildrandomforest(builder, 3)
    assert_equal [0.0], empty.call([])
    assert_equal 0.0, RAW.dfprocess0(empty, [])
    assert_equal 0.0, report.rmserror

    # The target depends only on the first input.
    data = (-10..10).flat_map { |x| (-3..3).map { |y| [x, y, x.negative? ? 2.0 : 4.0] } }
    RAW.dfbuildersetdataset(builder, data, 1)
    RAW.dfbuildersetseed(builder, 482)
    RAW.dfbuildersetrndvarsratio(builder, Float::MAX)
    RAW.dfbuildersetimportanceoobgini(builder)
    first, report = RAW.dfbuilderbuildrandomforest(builder, 17)
    assert_equal 0, report.topvars.first
    assert_in_delta 2.0, RAW.dfprocess0(first, [-9, 0]), 1e-10
    assert_equal(-1, RAW.dfclassify(first, [-9, 0]))

    RAW.dfbuildersetimportancepermutation(builder)
    second, report = RAW.dfbuilderbuildrandomforest(builder, 17)
    assert_equal 0, report.topvars.first
    assert_equal first.call([9, 0]), second.call([9, 0])
    assert_in_delta 4.0, second.call([9, 0]).first, 1e-10
    assert_operator RAW.dfbinarycompression(second), :>, 1.0
    assert_in_delta 4.0, RAW.dfunserialize(RAW.dfserialize(second)).call([9, 0]).first, 0.02

    RAW.dfbuildersetrndvarsauto(builder)
    RAW.dfbuildersetimportancenone(builder)
    _, report = RAW.dfbuilderbuildrandomforest(builder, 17)
    assert_equal [0.0, 0.0], report.varimportances
  end

  def test_legacy_training_status
    args = [CLASSIFICATION, CLASSIFICATION.length, 1, 2, 17]
    info, model, report = RAW.dfbuildrandomdecisionforest(*args, 0.8)
    assert_equal 1, info
    assert_equal 1, RAW.dfclassify(model, [25])
    assert_kind_of RAW::DFReport, report
    info, model, = RAW.dfbuildrandomdecisionforestx1(*args, 1, 0.8)
    assert_equal 1, info
    assert_equal 0, RAW.dfclassify(model, [-25])

    assert_equal [-1, nil], RAW.dfbuildrandomdecisionforest(*args, Float::NAN).first(2)
    assert_equal [-1, nil], RAW.dfbuildrandomdecisionforestx1(*args, 2, 0.8).first(2)
    assert_equal [-2, nil], RAW.dfbuildrandomdecisionforest([[0, 1e50]], 1, 1, 2, 5, 0.8).first(2)
    assert_raise(ArgumentError) { RAW.dfbuildersetdataset(RAW.dfbuildercreate, [[0, Float::NAN]], 2) }
  end

  def test_live_progress_while_fitting
    builder = RAW.dfbuildercreate
    data = Array.new(1600) do |i|
      [Math.sin(i), Math.cos(i), Math.sin(i * 0.3), Math.cos(i * 0.7), i % 3]
    end
    RAW.dfbuildersetdataset(builder, data, 3)
    RAW.dfbuildersetseed(builder, 19)
    RAW.dfbuildersetimportancepermutation(builder)
    worker = Thread.new { RAW.dfbuilderbuildrandomforest(builder, 350) }
    begin
      deadline = Process.clock_gettime(Process::CLOCK_MONOTONIC) + 8
      saw_progress = false
      while worker.alive? && Process.clock_gettime(Process::CLOCK_MONOTONIC) < deadline
        progress = RAW.dfbuilderpeekprogress(builder)
        if progress.positive? && progress < 1.0
          assert_raise(RuntimeError) { RAW.dfbuildersetseed(builder, 11) }
          saw_progress = true
          break
        end
        Thread.pass
      end
      assert saw_progress
    ensure
      worker.join
    end
    assert_equal 1.0, RAW.dfbuildergetprogress(builder)
  end

  def test_ruby_random_forest_trains_and_predicts
    features = (-8..8).map { |x| [x] }
    labels = (-8..8).map { |x| x.positive? ? 'positive' : 'nonpositive' }
    forest, report = Alglib.fit_random_forest(features, labels, task: :classification, trees: 31, seed: 0)
    assert_kind_of Alglib::Raw::DFReport, report
    assert_equal 'positive', forest.predict([6])
    assert_equal 'nonpositive', forest.predict([-6])
    duplicate, = Alglib.fit_random_forest(features, labels, task: :classification, trees: 31, seed: 0)
    assert_equal forest.call([1]), duplicate.call([1])
  end

  def test_ruby_random_forest_returns_a_failed_training_report
    limit = Float::MAX
    model, report = Alglib.fit_random_forest([[0], [1], [2], [3]], [limit, limit, -limit, -limit], trees: 5, seed: 0)
    assert_nil model
    assert_false report.success?
  end
end
