# frozen_string_literal: true

module Alglib
  def self.pearson_correlation_significance(...) = Raw.pearsoncorrelationsignificance(...)
  def self.spearman_rank_correlation_significance(...) = Raw.spearmanrankcorrelationsignificance(...)
  def self.f_test(...) = Raw.ftest(...)
  def self.one_sample_variance_test(...) = Raw.onesamplevariancetest(...)
  def self.wilcoxon_signed_rank_test(...) = Raw.wilcoxonsignedranktest(...)
  def self.mann_whitney_u_test(...) = Raw.mannwhitneyutest(...)
  def self.student_test_1(...) = Raw.studentttest1(...)
  def self.student_test_2(...) = Raw.studentttest2(...)
  def self.unequal_variance_t_test(...) = Raw.unequalvariancettest(...)

  def self.jarque_bera_test(values, ...)
    { 'p' => Raw.jarqueberatest(values, ...) }
  end
end
