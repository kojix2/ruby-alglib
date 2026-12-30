# frozen_string_literal: true

module Alglib
  # Evaluate the gamma function at x.
  # @overload gamma_function(x)
  def self.gamma_function(...) = Raw.gammafunction(...)

  # Return the logarithm of the absolute gamma value and the sign of gamma.
  # @overload lngamma(x)
  def self.lngamma(...) = Raw.lngamma(...)

  # Compute the Gaussian error function.
  # @overload error_function(x)
  def self.error_function(...) = Raw.errorfunction(...)

  # Compute the complementary error function directly for accurate tails.
  # @overload error_functionc(x)
  def self.error_functionc(...) = Raw.errorfunctionc(...)

  # Return the standard normal density at x.
  # @overload normal_pdf(x)
  def self.normal_pdf(...) = Raw.normalpdf(...)

  # Return the standard normal probability up to x.
  # @overload normal_cdf(x)
  def self.normal_cdf(...) = Raw.normalcdf(...)

  # Find x such that the error function at x equals y.
  # @overload inv_erf(y)
  def self.inv_erf(...) = Raw.inverf(...)

  # Invert the standard normal CDF. Use Alglib.normal_quantile for infinite endpoint values.
  # @overload inv_normal_cdf(p)
  def self.inv_normal_cdf(...) = Raw.invnormalcdf(...)

  # Return the joint standard normal density with correlation rho.
  # @overload bivariate_normal_pdf(x, y, rho)
  def self.bivariate_normal_pdf(...) = Raw.bivariatenormalpdf(...)

  # Return the probability of both coordinates lying below their respective thresholds.
  # @overload bivariate_normal_cdf(x, y, rho)
  def self.bivariate_normal_cdf(...) = Raw.bivariatenormalcdf(...)

  # Return the regularized incomplete beta function at x.
  # @overload incomplete_beta(a, b, x)
  def self.incomplete_beta(...) = Raw.incompletebeta(...)

  # Invert the regularized incomplete beta function with respect to x.
  # @overload inv_incomplete_beta(a, b, p)
  def self.inv_incomplete_beta(...) = Raw.invincompletebeta(...)

  # Compute the lower-tail Student t probability for df degrees of freedom.
  # @overload student_t_distribution(df, x)
  def self.student_t_distribution(...) = Raw.studenttdistribution(...)

  # Compute a Student t quantile from a lower-tail probability.
  # @overload inv_student_t_distribution(df, p)
  def self.inv_student_t_distribution(...) = Raw.invstudenttdistribution(...)

  # Compute the lower-tail F probability with numerator and denominator degrees of freedom.
  # @overload f_distribution(df1, df2, x)
  def self.f_distribution(...) = Raw.fdistribution(...)

  # Compute the upper-tail F probability.
  # @overload fc_distribution(df1, df2, x)
  def self.fc_distribution(...) = Raw.fcdistribution(...)

  # Invert the upper-tail probability returned by Alglib.fc_distribution.
  # @overload inv_f_distribution(df1, df2, p)
  def self.inv_f_distribution(...) = Raw.invfdistribution(...)

  # Compute the regularized lower incomplete gamma function.
  # @overload incomplete_gamma(a, x)
  def self.incomplete_gamma(...) = Raw.incompletegamma(...)

  # Compute the regularized upper incomplete gamma function.
  # @overload incomplete_gamma_c(a, x)
  def self.incomplete_gamma_c(...) = Raw.incompletegammac(...)

  # Invert the regularized upper incomplete gamma function with respect to x.
  # @overload inv_incomplete_gamma_c(a, p)
  def self.inv_incomplete_gamma_c(...) = Raw.invincompletegammac(...)

  # Compute the lower-tail chi-square probability.
  # @overload chi_square_distribution(df, x)
  def self.chi_square_distribution(...) = Raw.chisquaredistribution(...)

  # Compute the upper-tail chi-square probability.
  # @overload chi_square_c_distribution(df, x)
  def self.chi_square_c_distribution(...) = Raw.chisquarecdistribution(...)

  # Return the chi-square threshold with upper-tail probability p.
  # @overload inv_chi_square_distribution(df, p)
  def self.inv_chi_square_distribution(...) = Raw.invchisquaredistribution(...)

  # Return the probability of at most k successes in n trials with success probability p.
  # @overload binomial_distribution(k, n, p)
  def self.binomial_distribution(...) = Raw.binomialdistribution(...)

  # Return the probability of more than k successes in n trials.
  # @overload binomial_c_distribution(k, n, p)
  def self.binomial_c_distribution(...) = Raw.binomialcdistribution(...)

  # Solve for the success probability that gives the requested lower-tail probability.
  # @overload inv_binomial_distribution(k, n, probability)
  def self.inv_binomial_distribution(...) = Raw.invbinomialdistribution(...)

  # Evaluate the exponential integral Ei at x.
  # @overload exponential_integralei(x)
  def self.exponential_integralei(...) = Raw.exponentialintegralei(...)

  # Evaluate the generalized exponential integral of order n at x.
  # @overload exponential_integralen(x, n)
  def self.exponential_integralen(...) = Raw.exponentialintegralen(...)

  # Return the probability of at most k events for a Poisson count.
  # @overload poisson_distribution(k, mean)
  def self.poisson_distribution(...) = Raw.poissondistribution(...)

  # Return the probability of more than k events for a Poisson count.
  # @overload poisson_c_distribution(k, mean)
  def self.poisson_c_distribution(...) = Raw.poissoncdistribution(...)

  # Solve for the Poisson mean that gives the requested lower-tail probability.
  # @overload inv_poisson_distribution(k, probability)
  def self.inv_poisson_distribution(...) = Raw.invpoissondistribution(...)

  # Evaluate the beta function at a and b.
  # @overload beta(a, b)
  def self.beta(...) = Raw.beta(...)

  # Return a hash with mean, variance, skewness and excess kurtosis.
  # @overload sample_moments(values, n = nil)
  def self.sample_moments(...) = Raw.samplemoments(...)

  # Return the arithmetic mean of all values or the first n.
  # @overload sample_mean(values, n = nil)
  def self.sample_mean(...) = Raw.samplemean(...)

  # Estimate sample variance using the sample size minus one as the divisor.
  # @overload sample_variance(values, n = nil)
  def self.sample_variance(...) = Raw.samplevariance(...)

  # Return the third sample moment standardized by the sample standard deviation.
  # @overload sample_skewness(values, n = nil)
  def self.sample_skewness(...) = Raw.sampleskewness(...)

  # Return the standardized fourth sample moment minus three.
  # @overload sample_kurtosis(values, n = nil)
  def self.sample_kurtosis(...) = Raw.samplekurtosis(...)

  # Return the mean absolute deviation about the arithmetic mean.
  # @overload sample_adev(values, n = nil)
  def self.sample_adev(...) = Raw.sampleadev(...)

  # Return the middle observation or the average of the two middle observations after sorting.
  # @overload sample_median(values, n = nil)
  def self.sample_median(...) = Raw.samplemedian(...)

  # Return the interpolated sample quantile at probability p between zero and one.
  # @overload sample_percentile(values, p, n = nil)
  def self.sample_percentile(...) = Raw.samplepercentile(...)

  # Compute the sample covariance of paired observations.
  # @overload cov2(x, y, n = nil)
  def self.cov2(...) = Raw.cov2(...)

  # Compute the Pearson correlation for two vectors or their first n entries.
  # @overload pearson_corr2(x, y, n = nil)
  def self.pearson_corr2(...) = Raw.pearsoncorr2(...)

  # Compute the rank correlation for two vectors or their first n entries.
  # @overload spearman_corr2(x, y, n = nil)
  def self.spearman_corr2(...) = Raw.spearmancorr2(...)

  # Return the sample covariance matrix of the columns.
  # @overload cov_matrix(values, rows = nil, columns = nil, output: :array)
  def self.cov_matrix(*args, output: :array, **kwargs)
    ArrayInput.output(Raw.covm(*args, **kwargs), output)
  end

  # Return Pearson correlations between columns.
  # @overload pearson_corr_matrix(values, rows = nil, columns = nil, output: :array)
  def self.pearson_corr_matrix(*args, output: :array, **kwargs)
    ArrayInput.output(Raw.pearsoncorrm(*args, **kwargs), output)
  end

  # Return Spearman rank correlations between columns.
  # @overload spearman_corr_matrix(values, rows = nil, columns = nil, output: :array)
  def self.spearman_corr_matrix(*args, output: :array, **kwargs)
    ArrayInput.output(Raw.spearmancorrm(*args, **kwargs), output)
  end

  # Return covariances between each column of x and each column of y.
  # @overload cov_matrix2(x, y, rows = nil, x_columns = nil, y_columns = nil, output: :array)
  def self.cov_matrix2(*args, output: :array, **kwargs)
    ArrayInput.output(Raw.covm2(*args, **kwargs), output)
  end

  # Return Pearson correlations between columns of two matrices.
  # @overload pearson_corr_matrix2(x, y, rows = nil, x_columns = nil, y_columns = nil, output: :array)
  def self.pearson_corr_matrix2(*args, output: :array, **kwargs)
    ArrayInput.output(Raw.pearsoncorrm2(*args, **kwargs), output)
  end

  # Return rank correlations between columns of two matrices.
  # @overload spearman_corr_matrix2(x, y, rows = nil, x_columns = nil, y_columns = nil, output: :array)
  def self.spearman_corr_matrix2(*args, output: :array, **kwargs)
    ArrayInput.output(Raw.spearmancorrm2(*args, **kwargs), output)
  end

  # Return two-sided and one-sided p-values for a Pearson correlation from n observations.
  # @overload pearson_correlation_significance(r, n)
  def self.pearson_correlation_significance(...) = Raw.pearsoncorrelationsignificance(...)

  # Return p-values for a Spearman rank correlation from n observations.
  # @overload spearman_rank_correlation_significance(r, n)
  def self.spearman_rank_correlation_significance(...) = Raw.spearmanrankcorrelationsignificance(...)

  # Test equality of variances for two independent samples.
  # @overload f_test(x, y, n = nil, m = nil)
  def self.f_test(...) = Raw.ftest(...)

  # Test the sample against a specified population variance.
  # @overload one_sample_variance_test(values, variance, n = nil)
  def self.one_sample_variance_test(...) = Raw.onesamplevariancetest(...)

  # Test a hypothesized center using signed ranks.
  # @overload wilcoxon_signed_rank_test(values, median, n = nil)
  def self.wilcoxon_signed_rank_test(...) = Raw.wilcoxonsignedranktest(...)

  # Compare two independent samples using the Mann–Whitney U statistic.
  # @overload mann_whitney_u_test(x, y, n = nil, m = nil)
  def self.mann_whitney_u_test(...) = Raw.mannwhitneyutest(...)

  # Run a one-sample t-test against the specified mean and return a p-value hash.
  # @overload student_test_1(values, mean, n = nil)
  def self.student_test_1(...) = Raw.studentttest1(...)

  # Run a two-sample t-test assuming equal population variances.
  # @overload student_test_2(x, y, n = nil, m = nil)
  def self.student_test_2(...) = Raw.studentttest2(...)

  # Run Welch's two-sample t-test and return a p-value hash.
  # @overload unequal_variance_t_test(x, y, n = nil, m = nil)
  def self.unequal_variance_t_test(...) = Raw.unequalvariancettest(...)

  # Return principal variances and basis columns under the string keys s2 and v.
  # @overload pca_build_basis(observations, rows = nil, columns = nil)
  def self.pca_build_basis(...) = Raw.pcabuildbasis(...)

  # Return Ai, its derivative, Bi and its derivative at x.
  # @overload airy(x)
  def self.airy(...) = Raw.airy(...)

  # Evaluate the modified Bessel function of the first kind of order zero.
  # @overload bessel_i0(x)
  def self.bessel_i0(...) = Raw.besseli0(...)

  # Evaluate the modified Bessel function of the first kind of order one.
  # @overload bessel_i1(x)
  def self.bessel_i1(...) = Raw.besseli1(...)

  # Evaluate the Bessel function of the first kind of order zero.
  # @overload bessel_j0(x)
  def self.bessel_j0(...) = Raw.besselj0(...)

  # Evaluate the Bessel function of the first kind of order one.
  # @overload bessel_j1(x)
  def self.bessel_j1(...) = Raw.besselj1(...)

  # Evaluate the Bessel function of the first kind of integer order n.
  # @overload bessel_jn(n, x)
  def self.bessel_jn(...) = Raw.besseljn(...)

  # Evaluate the modified Bessel function of the second kind of order zero.
  # @overload bessel_k0(x)
  def self.bessel_k0(...) = Raw.besselk0(...)

  # Evaluate the modified Bessel function of the second kind of order one.
  # @overload bessel_k1(x)
  def self.bessel_k1(...) = Raw.besselk1(...)

  # Evaluate the modified Bessel function of the second kind of integer order n.
  # @overload bessel_kn(n, x)
  def self.bessel_kn(...) = Raw.besselkn(...)

  # Evaluate the Bessel function of the second kind of order zero.
  # @overload bessel_y0(x)
  def self.bessel_y0(...) = Raw.bessely0(...)

  # Evaluate the Bessel function of the second kind of order one.
  # @overload bessel_y1(x)
  def self.bessel_y1(...) = Raw.bessely1(...)

  # Evaluate the Bessel function of the second kind of integer order n.
  # @overload bessel_yn(n, x)
  def self.bessel_yn(...) = Raw.besselyn(...)

  # Evaluate Dawson's integral at x.
  # @overload dawson_integral(x)
  def self.dawson_integral(...) = Raw.dawsonintegral(...)

  # Evaluate the complete elliptic integral of the second kind with parameter m.
  # @overload elliptic_integral_e(m)
  def self.elliptic_integral_e(...) = Raw.ellipticintegrale(...)

  # Evaluate the complete elliptic integral of the first kind with parameter m.
  # @overload elliptic_integral_k(m)
  def self.elliptic_integral_k(...) = Raw.ellipticintegralk(...)

  # Evaluate the complete elliptic integral K using the complementary parameter 1 − m.
  # @overload elliptic_integral_k_high_precision(complement)
  def self.elliptic_integral_k_high_precision(...) = Raw.ellipticintegralkhighprecision(...)

  # Return the Fresnel cosine and sine integrals, in that order.
  # @overload fresnel_integral(x)
  def self.fresnel_integral(...) = Raw.fresnelintegral(...)

  # Return the hyperbolic sine and cosine integrals.
  # @overload hyperbolic_sine_cosine_integrals(x)
  def self.hyperbolic_sine_cosine_integrals(...) = Raw.hyperbolicsinecosineintegrals(...)

  # Evaluate the incomplete elliptic integral of the second kind.
  # @overload incomplete_elliptic_integral_e(phi, m)
  def self.incomplete_elliptic_integral_e(...) = Raw.incompleteellipticintegrale(...)

  # Evaluate the incomplete elliptic integral of the first kind.
  # @overload incomplete_elliptic_integral_k(phi, m)
  def self.incomplete_elliptic_integral_k(...) = Raw.incompleteellipticintegralk(...)

  # Return the Jacobi functions sn, cn, dn and the amplitude.
  # @overload jacobian_elliptic_functions(u, m)
  def self.jacobian_elliptic_functions(...) = Raw.jacobianellipticfunctions(...)

  # Evaluate the logarithmic derivative of the gamma function.
  # @overload psi(x)
  def self.psi(...) = Raw.psi(...)

  # Return the sine and cosine integrals.
  # @overload sine_cosine_integrals(x)
  def self.sine_cosine_integrals(...) = Raw.sinecosineintegrals(...)

  # Return the lower-tail standard normal probability.
  # @overload normal_distribution(x)
  def self.normal_distribution(...) = Raw.normaldistribution(...)

  # Return the standard normal quantile for a lower-tail probability.
  # @overload inv_normal_distribution(p)
  def self.inv_normal_distribution(...) = Raw.invnormaldistribution(...)

  # Test the specified population median using a one-sample sign test.
  # @overload one_sample_sign_test(values, median, n = nil)
  def self.one_sample_sign_test(...) = Raw.onesamplesigntest(...)
end
