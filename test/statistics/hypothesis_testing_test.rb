# frozen_string_literal: true

require_relative '../test_helper'

class HypothesisTestsTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_parametric_hypothesis_tests_match_r
    x = [1, 3, 4, 7, 9, 10]
    y = [2, 4, 7, 8, 9, 11]
    setup = "x <- c(#{x.join(',')}); y <- c(#{y.join(',')})"
    assert_in_delta r(setup, 'var.test(x,y)$p.value').to_f, RAW.ftest(x, y).fetch('bothtails'), DELTA
    assert_in_delta r(setup, 't.test(x,y,var.equal=TRUE)$p.value').to_f,
                    RAW.studentttest2(x, y).fetch('bothtails'), DELTA
    assert_in_delta r(setup, 't.test(x,y)$p.value').to_f,
                    RAW.unequalvariancettest(x, y).fetch('bothtails'), DELTA
    assert_in_delta r(setup, 't.test(x,mu=4)$p.value').to_f, RAW.studentttest1(x, 4).fetch('bothtails'), DELTA
    assert_in_delta r(setup, 'p <- pchisq(5*var(x)/4,5); 2*min(p,1-p)').to_f,
                    RAW.onesamplevariancetest(x, 4).fetch('bothtails'), DELTA
    assert_in_delta r('2*pt(-abs(0.4*sqrt(16/(1-0.4^2))),16)').to_f,
                    RAW.pearsoncorrelationsignificance(0.4, 18).fetch('bothtails'), DELTA
  end

  def test_exact_sign_and_rank_tests_detect_a_large_difference
    positive = [1, 2, 3, 4, 5, 6, 7, 8]
    sign = RAW.onesamplesigntest(positive + [:unused], 0, positive.size)
    assert_in_delta 2.0 / 256, sign.fetch('bothtails'), 1e-12
    assert_operator RAW.wilcoxonsignedranktest(positive, 0).fetch('bothtails'), :<, 0.05
    assert_operator RAW.mannwhitneyutest(positive, positive.map { |n| n + 100 }).fetch('bothtails'), :<, 0.01
    assert_operator RAW.spearmanrankcorrelationsignificance(0.9, 30).fetch('bothtails'), :<, 0.01
    assert_operator RAW.jarqueberatest(Array.new(39, 0) + [30]), :<, 0.05
  end
end
