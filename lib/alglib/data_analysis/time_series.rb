# frozen_string_literal: true

module Alglib
  # Return a smoothed copy using a trailing window and a simple mean or local linear fit.
  def self.moving_average(values, window:, method: :simple, output: :array)
    data = Arguments.vector!(values, 'values')
    Arguments.integer!(window, 'window', min: 1)
    result = case method
             when :simple then Raw.filtersma(data, window)
             when :linear then Raw.filterlrma(data, window)
             else raise ArgumentError, 'unknown moving average'
             end
    ArrayInput.output(result, output)
  end

  # Return an exponentially smoothed copy with the given weight on new observations.
  def self.exponential_moving_average(values, alpha:, output: :array)
    result = Raw.filterema(Arguments.vector!(values, 'values'), Arguments.in_range!(alpha, 0..1, 'alpha'))
    ArrayInput.output(result, output)
  end

  class SingularSpectrum
    def initialize(values, window:, components:, realtime:, seed:, memory_limit: nil, power_up: nil)
      values = Arguments.vector!(values, 'values')
      Arguments.integer!(window, 'window', min: 2)
      components = ArrayInput.array(components)
      if components.is_a?(Array)
        basis = Arguments.matrix!(components, 'basis', rows: window)
        components = basis.first.size
      end
      Arguments.integer!(components, 'components', min: 1)
      Arguments.boolean!(realtime, 'realtime')
      raise ArgumentError, 'expected components < window <= sample size' unless components < window && window <= values.size

      @model = Raw.ssacreate
      Raw.ssasetwindow(@model, window)
      Raw.ssasetseed(@model, Seeds.native(seed)) unless seed.nil?
      if basis
        raise ArgumentError, 'a supplied basis is fixed' if realtime

        Raw.ssasetalgoprecomputed(@model, basis, window, components)
      elsif realtime
        Raw.ssasetalgotopkrealtime(@model, components)
      else
        Raw.ssasetalgotopkdirect(@model, components)
      end
      unless memory_limit.nil?
        Raw.ssasetmemorylimit(@model, Arguments.integer!(memory_limit, 'memory_limit', min: 1))
      end
      unless power_up.nil?
        Raw.ssasetpoweruplength(@model, Arguments.integer!(power_up, 'power_up', min: 1))
      end
      Raw.ssaaddsequence(@model, values)
      @length = values.size
    end

    # Return [trend, noise] for the training series or a new series.
    def decompose(values = nil)
      return Raw.ssaanalyzelast(@model, @length) if values.nil?

      Raw.ssaanalyzesequence(@model, Arguments.vector!(values, 'values'))
    end

    # Predict the next steps from the fitted sequence or a supplied history. Set windows to average several
    # forecasts.
    def forecast(steps, values: nil, windows: nil)
      Arguments.integer!(steps, 'steps', min: 1)
      Arguments.integer!(windows, 'windows', min: 1) unless windows.nil?
      if values.nil?
        windows ? Raw.ssaforecastavglast(@model, steps, windows) : Raw.ssaforecastlast(@model, steps)
      else
        values = Arguments.vector!(values, 'values')
        windows ? Raw.ssaforecastavgsequence(@model, values, steps, windows) : Raw.ssaforecastsequence(@model, values, steps)
      end
    end

    # Add one observation or a sequence, update the model and return it.
    def append(values, update: 1.0)
      update = Arguments.nonnegative!(update, 'update')
      values = ArrayInput.array(values)
      if values.is_a?(Array)
        Raw.ssaappendsequenceandupdate(@model, Arguments.vector!(values, 'values'), update)
        @length += values.size
      else
        Raw.ssaappendpointandupdate(@model, Arguments.number!(values, 'value'), update)
        @length += 1
      end
      self
    end

    # Return the trend and noise for the most recent window.
    def last_window = Raw.ssaanalyzelastwindow(@model).take(2)

    # Return the basis matrix and associated singular values.
    def basis = Raw.ssagetbasis(@model).take(2)

    # Return the coefficients of the linear recurrence used for forecasting.
    def recurrence = Raw.ssagetlrr(@model).first
  end

  # Fit a singular spectrum model to a series. Supply the number of components or a fixed basis matrix.
  def self.ssa(values, window:, components:, realtime: false, seed: nil, memory_limit: nil, power_up: nil)
    SingularSpectrum.new(values, window: window, components: components, realtime: realtime, seed: seed,
                         memory_limit: memory_limit, power_up: power_up)
  end

  # Estimate a column-stochastic transition matrix from one or more tracks.
  def self.fit_markov_chain(tracks, entry: nil, exit: nil, prior: nil, regularization: nil, weights: nil,
                            fixed: {}, bounds: {}, constraints: nil)
    tracks = ArrayInput.array(tracks)
    raise ArgumentError, 'expected a track or list of tracks' unless tracks.is_a?(Array) && tracks.first.is_a?(Array)

    tracks = [tracks] unless tracks.first.first.is_a?(Array)
    size = Arguments.matrix!(tracks.first, 'track').first.size
    [entry, exit].compact.each do |index|
      Arguments.integer!(index, 'state index', min: 0)
      raise ArgumentError, 'state index out of range' if index >= size
    end
    state = if entry && exit
              Raw.mcpdcreateentryexit(size, entry, exit)
            elsif entry
              Raw.mcpdcreateentry(size, entry)
            elsif exit
              Raw.mcpdcreateexit(size, exit)
            else
              Raw.mcpdcreate(size)
            end
    tracks.each { |track| Raw.mcpdaddtrack(state, Arguments.matrix!(track, 'track', columns: size)) }
    Raw.mcpdsetprior(state, Arguments.matrix!(prior, 'prior', rows: size, columns: size)) unless prior.nil?
    Raw.mcpdsetpredictionweights(state, Arguments.vector!(weights, 'weights', size: size)) unless weights.nil?
    unless regularization.nil?
      Raw.mcpdsettikhonovregularizer(state, Arguments.nonnegative!(regularization, 'regularization'))
    end
    fixed.each { |(i, j), v| Raw.mcpdaddec(state, i, j, Arguments.in_range!(v, 0..1, 'probability')) }
    bounds.each do |(i, j), limits|
      Raw.mcpdaddbc(state, i, j, *Arguments.vector!(limits, 'bounds', size: 2))
    end
    apply_linear_constraints(:mcpd, state, constraints, size * size)
    Raw.mcpdsolve(state)
    solver_result(*Raw.mcpdresults(state))
  end
end
