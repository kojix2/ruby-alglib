# frozen_string_literal: true

module Alglib
  # Return [integral, report] for a smooth function on a finite interval.
  def self.integrate(left, right, &integrand)
    raise ArgumentError, 'an integrand block is required' unless integrand

    state = Raw.autogksmooth(left, right)
    Raw.autogkintegrate(state, ->(x, _left_distance, _right_distance) { integrand.call(x) })
    Raw.autogkresults(state)
  end
end
