# frozen_string_literal: true

require 'bigdecimal'
require_relative 'test_helper'

class NumericCompatibilityTest < Test::Unit::TestCase
  def test_mixed_real_inputs_and_callback_results
    coefficients = [[3, Rational(1, 2)], [BigDecimal('0.5'), 2.0]]
    rhs = [BigDecimal('7.5'), Rational(7, 1)]
    value, report = Alglib.solve_linear(coefficients, rhs)
    assert_operator report.terminationtype, :>, 0
    [2.0, 3.0].zip(value).each { |expected, actual| assert_in_delta expected, actual, 1e-10 }

    integral, report = Alglib.integrate(BigDecimal('0.25'), Rational(5, 4)) { Rational(3, 2) }
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 1.5, integral, 1e-10

    solution, report = Alglib.solve_ode([Rational(1, 2)], [0, BigDecimal('0.5'), 1]) { [BigDecimal('1.5')] }
    assert_operator report.terminationtype, :>, 0
    assert_in_delta 2.0, solution.values.last.first, 1e-10

    assert_in_delta 1.0, Alglib::Raw.samplemoments([BigDecimal('0.5'), Rational(3, 2)]).fetch('mean'), 1e-10
    assert_in_delta 0.5, Alglib::Raw.normalcdf(BigDecimal('0')), 1e-10
  end

  def test_complex_values_accept_rational_and_decimal_components
    sample = Complex(Rational(1, 2), BigDecimal('0.125'))
    expected = [Complex(2.0, 0.125), Complex(-1.0, 0.125)]
    input = [sample, Rational(3, 2)]
    raw = input.dup
    Alglib::Raw.fftc1d(raw)
    assert_equal expected, raw
    spectrum = Alglib.fft(input)
    assert_equal expected, spectrum
    spectrum.each do |value|
      assert_kind_of Float, value.real
      assert_kind_of Float, value.imag
    end
    assert_raise(ArgumentError) { Alglib.hartley_transform([Complex(1, 0)]) }
  end

  def test_validates_bounds_and_nonfinite_inputs
    assert_equal 1.0, Alglib.student_t_cdf(BigDecimal('Infinity'), degrees_of_freedom: 8)
    assert_raise(ArgumentError) { Alglib.student_t_cdf(BigDecimal('1e500'), degrees_of_freedom: 8) }
    assert_raise(ArgumentError) { Alglib.student_t_cdf(0, degrees_of_freedom: Rational(8, 1)) }
    assert_raise(ArgumentError) { Alglib.fft([Complex(0, BigDecimal('NaN'))]) }
    assert_raise(ArgumentError) do
      Alglib.least_squares([[2]], [4], threshold: 1 + Rational(1, 10**40))
    end
    assert_raise(ArgumentError) do
      Alglib.solve_ode([1], [0, 1], initial_step: BigDecimal('-1e-500')) { [1] }
    end
  end

  def test_quantiles_preserve_exact_probability_boundaries
    reference = RReference.evaluate('list(normal = qnorm(1e-20, lower.tail = FALSE),
                                          student = qt(1e-20, 8, lower.tail = FALSE))')
    normal = Alglib.method(:normal_quantile)
    student = ->(p) { Alglib.student_t_quantile(p, degrees_of_freedom: 8) }
    [[normal, reference.fetch('normal')], [student, reference.fetch('student')]].each do |quantile, expected|
      [1 - Rational(1, 10**20), BigDecimal('0.99999999999999999999')].each do |probability|
        assert_in_delta expected, quantile.call(probability), 1e-9
      end
      assert_equal Float::INFINITY, quantile.call(BigDecimal('1'))
      assert_equal(-Float::INFINITY, quantile.call(Rational(0)))
      assert_raise(ArgumentError) { quantile.call(Rational(-1, 10**400)) }
      assert_raise(ArgumentError) { quantile.call(BigDecimal('1.00000000000000000001')) }
      assert_raise(FloatDomainError) { quantile.call(Rational(1, 10**400)) }
      assert_raise(FloatDomainError) { quantile.call(1 - Rational(1, 10**400)) }
    end
  end
end
