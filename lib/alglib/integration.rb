# frozen_string_literal: true

module Alglib
  # Return [integral, report] for a smooth function on a finite interval.
  def self.integrate(left, right, &integrand)
    raise ArgumentError, 'an integrand block is required' unless integrand

    left = Arguments.number!(left, 'left endpoint')
    right = Arguments.number!(right, 'right endpoint')
    state = Raw.autogksmooth(left, right)
    Raw.autogkintegrate(state, ->(x, _left_distance, _right_distance) { integrand.call(x) })
    solver_result(*Raw.autogkresults(state))
  end
end
