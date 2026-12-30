# frozen_string_literal: true

require_relative '../test_helper'

class HypothesisTestsTest < Test::Unit::TestCase
  def test_ruby_hypothesis_tests
    x = [1, 3, 4, 7, 9, 10]
    y = [2, 4, 7, 8, 9, 11]
    assert_equal RAW.ftest(x, y), Alglib.f_test(x, y)
    assert_equal RAW.studentttest1(x, 4), Alglib.student_test_1(x, 4)
    assert_equal RAW.studentttest2(x, y), Alglib.student_test_2(x, y)
    assert_equal RAW.unequalvariancettest(x, y), Alglib.unequal_variance_t_test(x, y)
    assert_equal RAW.onesamplevariancetest(x, 4), Alglib.one_sample_variance_test(x, 4)
    assert_equal RAW.pearsoncorrelationsignificance(0.4, 18), Alglib.pearson_correlation_significance(0.4, 18)
    assert_equal RAW.spearmanrankcorrelationsignificance(0.9, 30), Alglib.spearman_rank_correlation_significance(0.9, 30)
    assert_equal RAW.wilcoxonsignedranktest(x, 0), Alglib.wilcoxon_signed_rank_test(x, 0)
    assert_equal RAW.mannwhitneyutest(x, y), Alglib.mann_whitney_u_test(x, y)
    assert_equal RAW.jarqueberatest(x), Alglib.jarque_bera_test(x).fetch('p')
  end

  def test_sign_test
    assert_equal Alglib::Raw.onesamplesigntest([1, 2, 3], 0), Alglib.one_sample_sign_test([1, 2, 3], 0)
  end

  def test_t_test_signals_nonfinite_results_and_overflow_during_centering
    limit = Float::MAX
    assert_raise(FloatDomainError) { RAW.studentttest1([limit, limit, -limit], 0) }
    assert_raise(FloatDomainError) { Alglib.t_test([limit, limit, -limit]) }
    assert_raise(FloatDomainError) { Alglib.t_test([limit, 1, 2], [1, 2, 3], mean: -limit) }
  end

  RAW = Alglib::Raw

  def test_parametric_hypothesis_tests_match_r
    x = [1, 3, 4, 7, 9, 10]
    y = [2, 4, 7, 8, 9, 11]
    expected = RReference.evaluate(<<~R, x: x, y: y, correlation: 0.4)
      p <- pchisq(5 * var(x) / 4, 5)
      list(
        f = var.test(x, y)$p.value,
        equal_variance = t.test(x, y, var.equal = TRUE)$p.value,
        unequal_variance = t.test(x, y)$p.value,
        one_sample = t.test(x, mu = 4)$p.value,
        variance = 2 * min(p, 1 - p),
        pearson = 2 * pt(-abs(correlation * sqrt(16 / (1 - correlation^2))), 16)
      )
    R
    assert_in_delta expected.fetch('f'), RAW.ftest(x, y).fetch('bothtails'), DELTA
    assert_in_delta expected.fetch('equal_variance'), RAW.studentttest2(x, y).fetch('bothtails'), DELTA
    assert_in_delta expected.fetch('unequal_variance'), RAW.unequalvariancettest(x, y).fetch('bothtails'), DELTA
    assert_in_delta expected.fetch('one_sample'), RAW.studentttest1(x, 4).fetch('bothtails'), DELTA
    assert_in_delta expected.fetch('variance'), RAW.onesamplevariancetest(x, 4).fetch('bothtails'), DELTA
    assert_in_delta expected.fetch('pearson'), RAW.pearsoncorrelationsignificance(0.4, 18).fetch('bothtails'), DELTA
  end

  def test_ruby_t_test_with_a_nonzero_hypothesized_difference
    x = [1, 3, 4, 7, 9, 10]
    y = [2, 4, 7, 8, 9, 11]
    reference = RReference.evaluate(<<~R, x: x, y: y)
      list(one = t.test(x, mu = 4)$p.value,
           welch = t.test(x, y, mu = 1.5)$p.value,
           less = t.test(x, y, mu = 1.5, alternative = "less")$p.value,
           greater = t.test(x, y, mu = 1.5, alternative = "greater")$p.value,
           pooled = t.test(x, y, mu = 1.5, var.equal = TRUE)$p.value)
    R

    assert_in_delta reference.fetch('one'), Alglib.t_test(x, mean: 4).two_sided, DELTA
    p_values = Alglib.t_test(x, y, mean: 1.5)
    assert_in_delta reference.fetch('welch'), p_values.two_sided, DELTA
    assert_in_delta reference.fetch('less'), p_values.less, DELTA
    assert_in_delta reference.fetch('greater'), p_values.greater, DELTA
    assert_in_delta reference.fetch('pooled'),
                    Alglib.t_test(x, y, mean: 1.5, equal_variance: true).two_sided, DELTA
    assert_raise(ArgumentError) { Alglib.t_test([1]) }
    assert_raise(ArgumentError) { Alglib.t_test(x, equal_variance: false) }
  end

  def test_exact_sign_and_rank_tests_detect_a_large_difference
    positive = [1, 2, 3, 4, 5, 6, 7, 8]
    sign = RAW.onesamplesigntest(positive + [:unused], 0, positive.size)
    assert_in_delta 2.0 / 256, sign.fetch('bothtails'), 1e-12
    expected_sign = RReference.evaluate('binom.test(sum(x > 0), length(x))$p.value', x: positive)
    assert_in_delta expected_sign, sign.fetch('bothtails'), 1e-12
    assert_operator RAW.wilcoxonsignedranktest(positive, 0).fetch('bothtails'), :<, 0.05
    assert_operator RAW.mannwhitneyutest(positive, positive.map { |n| n + 100 }).fetch('bothtails'), :<, 0.01
    assert_operator RAW.spearmanrankcorrelationsignificance(0.9, 30).fetch('bothtails'), :<, 0.01
    assert_operator RAW.jarqueberatest(Array.new(39, 0) + [30]), :<, 0.05
  end
end
