# frozen_string_literal: true

require_relative '../test_helper'

class SpecialFunctionsTest < Test::Unit::TestCase
  # Reference values calculated independently with mpmath and distribution formulas.
  CASES = {
    airy: [[0.75], [0.17933630547864524, -0.19317520810437647, 1.0069309086332163, 0.6902997027368862]],
    besseli0: [[0.75], 1.1456467780440014],
    besseli1: [[0.75], 0.4019924615809222],
    besselj0: [[0.75], 0.8642422751666486],
    besselj1: [[0.75], 0.34924360217486217],
    besseljn: [[2, 0.75], 0.06707399729965055],
    besselk0: [[0.75], 0.6105824221164641],
    besselk1: [[0.75], 0.9495804669621403],
    besselkn: [[2, 0.75], 3.1427970006821715],
    bessely0: [[0.75], -0.1371727693857724],
    bessely1: [[0.75], -1.0375945507692854],
    besselyn: [[2, 0.75], -2.6297460326656554],
    beta: [[2, 3], 0.08333333333333333],
    binomialcdistribution: [[3, 8, 0.75], 0.9727020263671875],
    binomialdistribution: [[3, 8, 0.75], 0.0272979736328125],
    bivariatenormalcdf: [[0.75, -0.25, 0.35], 0.3499994857845563],
    bivariatenormalpdf: [[0.75, -0.25, 0.35], 0.1104215918953476],
    chebyshevcalculate: [[1, 2, 0.75], 0.125],
    chebyshevcoefficients: [[2], [-1, 0, 2]],
    chebyshevsum: [[[1, 2, 3], 2, 2, 0.75], 7.75],
    chisquarecdistribution: [[4, 0.75], 0.9450227583375868],
    chisquaredistribution: [[4, 0.75], 0.054977241662413225],
    dawsonintegral: [[0.75], 0.5230127677445182],
    ellipticintegrale: [[0.25], 1.4674622093394272],
    ellipticintegralk: [[0.25], 1.685750354812596],
    ellipticintegralkhighprecision: [[0.75], 1.685750354812596],
    errorfunction: [[0.75], 0.7111556336535151],
    errorfunctionc: [[0.75], 0.28884436634648486],
    exponentialintegralei: [[0.75], 1.2073328160012218],
    exponentialintegralen: [[0.75, 3], 0.1547666727239103],
    fcdistribution: [[4, 6, 0.75], 0.5925925925925926],
    fdistribution: [[4, 6, 0.75], 0.4074074074074074],
    fresnelintegral: [[0.75], [0.693525990787136, 0.20887711123338357]],
    fromchebyshev: [[[1, 2, 3], 2], [-2, 2, 6]],
    gammafunction: [[2.5], 1.329340388179137],
    hermitecalculate: [[2, 0.75], 0.25],
    hermitecoefficients: [[2], [-2, 0, 4]],
    hermitesum: [[[1, 2, 3], 2, 0.75], 4.75],
    hyperbolicsinecosineintegrals: [[0.75], [0.773836814456226, 0.43349600154499596]],
    incompletebeta: [[2, 3, 0.75], 0.94921875],
    incompleteellipticintegrale: [[0.75, 0.25], 0.7340004896489478],
    incompleteellipticintegralk: [[0.75, 0.25], 0.7666190343090966],
    incompletegamma: [[2, 0.75], 0.17335853270322427],
    incompletegammac: [[2, 0.75], 0.8266414672967758],
    invbinomialdistribution: [[3, 8, 0.0272979736328125], 0.75],
    invchisquaredistribution: [[4, 0.9450227583375868], 0.75],
    inverf: [[0.5], 0.4769362762044699],
    invfdistribution: [[4, 6, 0.5925925925925926], 0.75],
    invincompletebeta: [[2, 3, 0.94921875], 0.75],
    invincompletegammac: [[2, 0.8266414672967758], 0.75],
    invnormalcdf: [[0.8], 0.8416212335729142],
    invnormaldistribution: [[0.8], 0.8416212335729142],
    invpoissondistribution: [[3, 0.9927078334947887], 0.75],
    invstudenttdistribution: [[5, 0.7564878759703454], 0.75],
    jacobianellipticfunctions: [[0.75, 0.25], [0.6701113282238753, 0.7422606063816357, 0.9421983347186028, 0.7343587626602809]],
    laguerrecalculate: [[2, 0.75], -0.21875],
    laguerrecoefficients: [[2], [1, -2, 0.5]],
    laguerresum: [[[1, 2, 3], 2, 0.75], 0.84375],
    legendrecalculate: [[2, 0.75], 0.34375],
    legendrecoefficients: [[2], [-0.5, 0, 1.5]],
    legendresum: [[[1, 2, 3], 2, 0.75], 3.53125],
    lngamma: [[-0.5], [1.2655121234846454, -1]],
    normalcdf: [[0.75], 0.7733726476231318],
    normaldistribution: [[0.75], 0.7733726476231318],
    normalpdf: [[0.75], 0.30113743215480443],
    poissoncdistribution: [[3, 0.75], 0.007292166505211279],
    poissondistribution: [[3, 0.75], 0.9927078334947887],
    psi: [[0.75], -1.0858608797864722],
    sinecosineintegrals: [[0.75], [0.7269542471500869, 0.15216360098033024]],
    studenttdistribution: [[5, 0.75], 0.7564878759703454],
  }.freeze

  def test_ruby_scalar_functions
    CASES.each do |operation, (arguments, expected)|
      name = Alglib.singleton_methods(false).find { |m| m.to_s.delete('_') == operation.to_s }
      next if operation.to_s.match?(/chebyshev|hermite|legendre|laguerre/)

      assert_not_nil name, operation.to_s
      values = Array(Alglib.public_send(name, *arguments))
      Array(expected).zip(values).each { |a, b| assert_in_delta a, b, 1e-10 }
    end
  end

  def test_ruby_orthogonal_polynomials
    %i[chebyshev hermite legendre laguerre].each do |method|
      assert_equal CASES.fetch(:"#{method}coefficients").last, Alglib.orthogonal_coefficients(method, 2)
      assert_in_delta CASES.fetch(:"#{method}calculate").last, Alglib.orthogonal_polynomial(method, 2, 0.75), DELTA
      value = Alglib.orthogonal_series(method, [1, 2, 3], 0.75)
      expected = [1, 2, 3].each_with_index.sum { |c, i| c * Alglib.orthogonal_polynomial(method, i, 0.75) }
      assert_in_delta expected, value, DELTA
    end
    assert_equal [-2, 2, 6], Alglib.chebyshev_to_power([1, 2, 3])
    assert_in_delta 7.75, Alglib.orthogonal_series(:chebyshev_second, [1, 2, 3], 0.75), DELTA
    assert_in_delta 1.25, Alglib.orthogonal_polynomial(:chebyshev_second, 2, 0.75), DELTA
  end

  def test_special_functions_match_reference_values
    CASES.each { |operation, (arguments, expected)| assert_reference(operation, arguments, expected) }
  end

  def test_special_functions_and_distributions_also_match_r
    reference = RReference.evaluate(<<~R)
      x <- 0.75
      list(
        besseli0 = besselI(x, 0), besseli1 = besselI(x, 1),
        besselj0 = besselJ(x, 0), besselj1 = besselJ(x, 1), besseljn = besselJ(x, 2),
        besselk0 = besselK(x, 0), besselk1 = besselK(x, 1), besselkn = besselK(x, 2),
        bessely0 = besselY(x, 0), bessely1 = besselY(x, 1), besselyn = besselY(x, 2),
        beta = beta(2, 3), gammafunction = gamma(2.5), lngamma = c(lgamma(-0.5), sign(gamma(-0.5))),
        psi = digamma(x), incompletebeta = pbeta(x, 2, 3),
        incompletegamma = pgamma(x, 2), incompletegammac = pgamma(x, 2, lower.tail = FALSE),
        normalcdf = pnorm(x), normalpdf = dnorm(x), invnormalcdf = qnorm(0.8),
        binomialdistribution = pbinom(3, 8, x), binomialcdistribution = pbinom(3, 8, x, lower.tail = FALSE),
        poissondistribution = ppois(3, x), poissoncdistribution = ppois(3, x, lower.tail = FALSE),
        chisquaredistribution = pchisq(x, 4), chisquarecdistribution = pchisq(x, 4, lower.tail = FALSE),
        fdistribution = pf(x, 4, 6), fcdistribution = pf(x, 4, 6, lower.tail = FALSE),
        studenttdistribution = pt(x, 5), invstudenttdistribution = qt(0.7564878759703454, 5)
      )
    R

    reference.each do |name, expected|
      operation = name.to_sym
      assert_reference operation, CASES.fetch(operation).first, expected
    end
  end

  def test_ruby_distribution_quantiles_match_r
    p = 0.975
    reference = RReference.evaluate('list(normal = qnorm(p), student = qt(p, 8))', p: p)
    assert_in_delta reference.fetch('normal'), Alglib.normal_quantile(p), 1e-10
    assert_in_delta reference.fetch('student'), Alglib.student_t_quantile(p, degrees_of_freedom: 8), 1e-10
    assert_in_delta p, Alglib.student_t_cdf(reference.fetch('student'), degrees_of_freedom: 8), 1e-10
    assert_equal Float::INFINITY, Alglib.normal_quantile(1)
    assert_equal(-Float::INFINITY, Alglib.student_t_quantile(0, degrees_of_freedom: 8))
    assert_equal 1.0, Alglib.student_t_cdf(Float::INFINITY, degrees_of_freedom: 8)
    assert_raise(ArgumentError) { Alglib.student_t_quantile(1.1, degrees_of_freedom: 8) }
  end

  def test_polynomial_degrees_and_series_sizes_are_checked
    assert_raise(ArgumentError) { Alglib::Raw.laguerrecoefficients(-1) }
    assert_raise(ArgumentError) { Alglib::Raw.legendresum([1, 2], 2, 0.5) }
    assert_equal [-2.0, 2.0, 6.0], Alglib::Raw.fromchebyshev([1, 2, 3, :unused], 2)
  end

  private

  def assert_reference(operation, arguments, expected)
    values = Array(Alglib::Raw.public_send(operation, *arguments))
    reference = Array(expected)
    assert_equal reference.size, values.size, operation.to_s
    reference.zip(values).each do |value, actual|
      assert_in_delta value, actual, 1e-10 * [1.0, value.abs].max, operation.to_s
    end
  end
end
