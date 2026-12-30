# frozen_string_literal: true

module Alglib
  def self.moving_average(values, window:, method: :simple)
    data = Arguments.vector!(values, 'values')
    Arguments.integer!(window, 'window', min: 1)
    case method
    when :simple then Raw.filtersma(data, window)
    when :linear then Raw.filterlrma(data, window)
    else raise ArgumentError, 'unknown moving average'
    end
  end

  def self.exponential_moving_average(values, alpha:)
    Raw.filterema(Arguments.vector!(values, 'values'), Arguments.in_range!(alpha, 0..1, 'alpha'))
  end

  class SingularSpectrum
    def initialize(values, window:, components:, realtime:, seed:)
      values = Arguments.vector!(values, 'values')
      Arguments.integer!(window, 'window', min: 2)
      Arguments.integer!(components, 'components', min: 1)
      Arguments.boolean!(realtime, 'realtime')
      raise ArgumentError, 'expected components < window <= sample size' unless components < window && window <= values.size

      @model = Raw.ssacreate
      Raw.ssasetwindow(@model, window)
      Raw.ssasetseed(@model, Seeds.native(seed)) unless seed.nil?
      realtime ? Raw.ssasetalgotopkrealtime(@model, components) : Raw.ssasetalgotopkdirect(@model, components)
      Raw.ssaaddsequence(@model, values)
      @length = values.size
    end

    # Return [trend, noise] for the training series or a new series.
    def decompose(values = nil)
      return Raw.ssaanalyzelast(@model, @length) if values.nil?

      Raw.ssaanalyzesequence(@model, Arguments.vector!(values, 'values'))
    end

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

    def append(values, update: 1.0)
      update = Arguments.nonnegative!(update, 'update')
      if values.is_a?(Array)
        Raw.ssaappendsequenceandupdate(@model, Arguments.vector!(values, 'values'), update)
        @length += values.size
      else
        Raw.ssaappendpointandupdate(@model, Arguments.number!(values, 'value'), update)
        @length += 1
      end
      self
    end

    def basis = Raw.ssagetbasis(@model).take(2)
    def recurrence = Raw.ssagetlrr(@model).first
  end

  def self.ssa(values, window:, components:, realtime: false, seed: nil)
    SingularSpectrum.new(values, window: window, components: components, realtime: realtime, seed: seed)
  end

  # Estimate a column-stochastic transition matrix from one or more tracks.
  def self.fit_markov_chain(tracks, entry: nil, exit: nil, prior: nil, regularization: nil, weights: nil,
                            fixed: {}, bounds: {})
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
    Raw.mcpdsolve(state)
    solver_result(*Raw.mcpdresults(state))
  end
end
