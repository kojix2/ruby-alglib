# frozen_string_literal: true

module Alglib
  # Forward discrete Fourier transform. The result contains all frequencies.
  def self.fft(values)
    return Raw.fftc1d(values.dup) if values.any?(Complex)

    Raw.fftr1d(values)
  end

  # Inverse discrete Fourier transform of the full complex spectrum.
  def self.ifft(spectrum)
    Raw.fftc1dinv(spectrum.dup)
  end

  # Return [integral, report] for a smooth function on a finite interval.
  def self.integrate(left, right, &integrand)
    raise ArgumentError, 'an integrand block is required' unless integrand

    state = Raw.autogksmooth(left, right)
    Raw.autogkintegrate(state, ->(x, _left_distance, _right_distance) { integrand.call(x) })
    Raw.autogkresults(state)
  end

  # Return [points, solution, report]. The block receives (y, x) and returns dy/dx.
  def self.solve_ode(initial, points, tolerance: 1e-8, step: 0.0, &derivative)
    raise ArgumentError, 'a derivative block is required' unless derivative

    state = Raw.odesolverrkck(initial, points, tolerance, step)
    Raw.odesolversolve(state, derivative)
    Raw.odesolverresults(state)
  end

  # Return [point, report]. With diff_step, the block returns a value.
  # Otherwise the block returns [value, gradient].
  def self.minimize_lbfgs(initial, memory: [initial.length, 5].min, diff_step: nil,
                          epsg: 1e-6, epsf: 0.0, epsx: 0.0, max_iterations: 0,
                          progress: nil, &objective)
    raise ArgumentError, 'an objective block is required' unless objective

    state = if diff_step.nil?
              Raw.minlbfgscreate(memory, initial)
            else
              Raw.minlbfgscreatef(memory, initial, diff_step)
            end
    Raw.minlbfgssetcond(state, epsg, epsf, epsx, max_iterations)
    Raw.minlbfgssetxrep(state, true) if progress
    Raw.minlbfgsoptimize(state, objective, progress)
    Raw.minlbfgsresults(state)
  end
end
