# frozen_string_literal: true

require_relative '../test_helper'

class NonlinearLeastSquaresTest < Test::Unit::TestCase
  RAW = Alglib::Raw
  EXPONENTIAL = ->(c, x) { c[0] * Math.exp(c[1] * x[0]) }
  EXPONENTIAL_GRADIENT = lambda do |c, x|
    term = Math.exp(c[1] * x[0])
    [c[0] * term, [term, c[0] * x[0] * term]]
  end
  LINE = ->(c, x) { c[0] + c[1] * x[0] }
  LINE_GRADIENT = ->(c, x) { [LINE.call(c, x), [1.0, x[0]]] }

  def test_numerical_and_analytic_fitters_recover_exponential_coefficients
    x = Array.new(10) { |i| [i / 8.0] }
    y = x.map { |row| EXPONENTIAL.call([2.0, 0.7], row) }
    weighted_y = y + [1e5]
    weighted_x = x + [[0.25]]
    weights = [1.0] * y.size + [0.0]
    fitters = [
      [RAW.lsfitcreatef(x + [nil], y, [1, 0, nil], 1e-5, x.size, 1, 2), nil],
      [RAW.lsfitcreatewf(weighted_x, weighted_y, weights, [1, 0], 1e-5), nil],
      [RAW.lsfitcreatefg(x, y, [1, 0]), EXPONENTIAL_GRADIENT],
      [RAW.lsfitcreatewfg(weighted_x, weighted_y, weights, [1, 0]), EXPONENTIAL_GRADIENT]
    ]
    fitters.each do |state, derivative|
      assert_kind_of RAW::LSFitState, state
      RAW.lsfitsetcond(state, 1e-9, 250)
      RAW.lsfitsetnonmonotonicsteps(state, 2)
      RAW.lsfitsetscale(state, [2.0, 0.7])
      RAW.lsfitsetstpmax(state, 1.0)
      if derivative
        RAW.lsfitsetgradientcheck(state, 1e-4)
      else
        RAW.lsfitsetnumdiff(state, 2)
      end
      RAW.lsfitfit(state, EXPONENTIAL, derivative)
      coefficients, report = RAW.lsfitresults(state)
      assert_coefficients [2.0, 0.7], coefficients
      assert_operator report.terminationtype, :>, 0
      assert_in_delta 0.0, report.wrmserror, 1e-7
    end
  end

  def test_box_and_linear_constraints_limit_the_fit
    x = Array.new(5) { |i| [i.to_f] }
    y = x.map { |row| LINE.call([2.0, 3.0], row) }
    state = RAW.lsfitcreatefg(x, y, [1.0, 0.0])
    RAW.lsfitsetscale(state, [1, 1])
    RAW.lsfitsetbc(state, [-Float::INFINITY, 0], [Float::INFINITY, 2])
    assert_raise(ArgumentError) { RAW.lsfitsetbc(state, [8, 3], [9, 2]) }
    assert_raise(ArgumentError) { RAW.lsfitsetlc(state, [[1, 0, 1]], []) }
    RAW.lsfitsetlc(state, [[1, 0, 1], nil], [0, nil], 1)
    RAW.lsfitsetxrep(state, true)
    points = []
    progress = ->(c, error) { points << [c, error] }
    RAW.lsfitfit(state, LINE, LINE_GRADIENT, progress)
    coefficients, report = RAW.lsfitresults(state)

    assert_coefficients [1.0, 2.0], coefficients
    assert_operator report.terminationtype, :>, 0
    assert_operator points.size, :>, 0
    assert points.all? { |c, error| c.length == 2 && error.finite? }
  end

  def test_stepwise_fit_can_resume_after_an_invalid_reply
    x = [[0.0], [1.0], [2.0], [3.0]]
    state = RAW.lsfitcreatefg(x, [1, 3, 5, 7], [0, 0])
    assert_raise(RuntimeError) { RAW.lsfitresults(state) }
    query = RAW.lsfititeration(state)
    kinds = {}
    assert_raise(ArgumentError) { RAW.lsfititeration(state, nil) }
    assert_raise(RuntimeError) { RAW.lsfitsetcond(state, 1e-6, 20) }
    while query
      kind, c, point = query
      kinds[kind] = true
      reply = kind == :gradient ? LINE_GRADIENT.call(c, point) : LINE.call(c, point)
      query = RAW.lsfititeration(state, reply)
    end
    assert kinds[:gradient]
    assert kinds[:value]
    coefficients, report = RAW.lsfitresults(state)
    assert_coefficients [1, 2], coefficients
    assert_operator report.terminationtype, :>, 0
  end

  def test_invalid_analytic_derivatives_report_the_parameter_index
    state = RAW.lsfitcreatefg([[0.0], [1.0], [2.0]], [1.0, 3.0, 5.0], [0.0, 0.0])
    RAW.lsfitsetgradientcheck(state, 0.01)
    assert_raise(ArgumentError) { RAW.lsfitfit(state, LINE) }
    incorrect_gradient = ->(c, x) { [LINE.call(c, x), [50.0, x[0]]] }
    RAW.lsfitfit(state, LINE, incorrect_gradient)
    _coefficients, report = RAW.lsfitresults(state)
    assert_equal(-7, report.terminationtype)
    assert_equal 0, report.varidx
  end

  def test_ruby_nonlinear_fit_accepts_numerical_and_analytic_gradients
    x = [[0], [1], [2], [3]]
    y = [1, 3, 5, 7]
    gradient = ->(_parameters, point) { [1.0, point.first] }
    [{}, { diff_step: 1e-5 }, { gradient: gradient }].each do |options|
      fit, report = Alglib.fit_nonlinear_least_squares(x, y, initial: [0, 0], step_tolerance: 1e-9, **options, &LINE)
      assert_coefficients [1, 2], fit
      assert_operator report.terminationtype, :>, 0
    end
    assert_raise(ArgumentError) { Alglib.fit_nonlinear_least_squares(x, [1], initial: [0, 0], &LINE) }
    assert_raise(ArgumentError) do
      Alglib.fit_nonlinear_least_squares(x, y, initial: [0, 0], gradient: gradient, diff_step: 1e-5, &LINE)
    end
  end

  def test_ruby_nonlinear_fit_retains_its_report_on_overflow
    fit, report = Alglib.fit_nonlinear_least_squares([[0], [1]], [Float::MAX, -Float::MAX], initial: [0],
                                                    max_iterations: 3) { |parameters, _row| parameters.first }
    assert_nil fit
    assert_equal(-8, report.terminationtype)
  end

  private

  def assert_coefficients(expected, actual)
    assert_equal expected.length, actual.length
    expected.zip(actual).each { |value, coefficient| assert_in_delta value, coefficient, 1e-7 }
  end
end
