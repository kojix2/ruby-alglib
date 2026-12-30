# frozen_string_literal: true

module Alglib
  MCMCSample = Struct.new(:points, :log_densities)

  # The block returns a log density up to an additive constant. An initial
  # population is an array of points. Each epoch retains one draw per walker.
  def self.mcmc(initial, epochs:, **options, &log_density)
    mcmc_batches(initial, epochs: epochs, **options, &log_density).first
  end

  # Lazily draw successive batches from the same chain with a single burn-in.
  def self.mcmc_batches(initial, epochs:, walkers: 8, method: :gaussian, burn_in: 0, thinning: 1, seed: nil,
                        spread: 1.0, covariance: nil, temperatures: nil, scale: nil, progress: nil, &log_density)
    raise ArgumentError, 'a log density block is required' unless log_density
    raise ArgumentError, 'covariance requires :gaussian' if !covariance.nil? && method != :gaussian

    Arguments.integer!(epochs, 'epochs', min: 1)
    Arguments.integer!(walkers, 'walkers', min: 1)
    Arguments.integer!(burn_in, 'burn_in', min: 0)
    Arguments.integer!(thinning, 'thinning', min: 1)
    initial = ArrayInput.array(initial)
    if initial.is_a?(Array) && initial.first.is_a?(Array)
      population = Arguments.matrix!(initial, 'initial population')
      size = population.first.size
      state = Raw.mcmccreatefrompopulation(population)
    else
      initial = Arguments.vector!(initial, 'initial point')
      size = initial.size
      state = Raw.mcmccreate1(initial, Arguments.positive!(spread, 'spread'))
    end
    Raw.mcmcsetseed(state, Seeds.native(seed)) unless seed.nil?
    case method
    when :gaussian
      if covariance.nil?
        covariance = Array.new(size) { |i| Array.new(size) { |j| i == j ? 1.0 : 0.0 } }
      else
        covariance = Arguments.square!(covariance, complex: false, hermitian: true)
        raise ArgumentError, 'wrong covariance size' unless covariance.size == size
      end
      Raw.mcmcsetalgogaussian(state, walkers, epochs, covariance, true)
    when :goodman_weare then Raw.mcmcsetalgogoodmanweare(state, walkers, epochs)
    when :stretch then Raw.mcmcsetalgostretch(state, walkers, epochs)
    when :walk then Raw.mcmcsetalgowalk(state, walkers, epochs, 2)
    when :differential_evolution then Raw.mcmcsetalgode(state, walkers, epochs)
    when :snooker then Raw.mcmcsetalgodesnooker(state, walkers, epochs)
    else raise ArgumentError, 'unknown proposal method'
    end
    set_scale(:mcmc, state, scale, size)
    if temperatures.is_a?(Hash)
      unless (temperatures.keys - %i[count maximum adaptation]).empty? && temperatures.key?(:count) && temperatures.key?(:maximum)
        raise ArgumentError, 'adaptive temperatures require count and maximum'
      end
      maximum = Arguments.positive!(temperatures[:maximum], 'maximum')
      Raw.mcmcsetsartemperatureladder(state, maximum, Arguments.integer!(temperatures[:count], 'count', min: 2))
      if temperatures.key?(:adaptation)
        rate, decay = Arguments.vector!(temperatures[:adaptation], 'adaptation', size: 2)
        Raw.mcmcsetladderadaptationrate(state, Arguments.nonnegative!(rate, 'rate'), Arguments.nonnegative!(decay, 'decay'))
      end
    elsif !temperatures.nil?
      Raw.mcmcsetfixedtemperatureladder(state, Arguments.vector!(temperatures, 'temperatures'))
    end
    Raw.mcmcsetburninlength(state, burn_in)
    Raw.mcmcsetthinningfactor(state, thinning)
    stopped = false
    unless progress.nil?
      raise ArgumentError, 'progress must be callable' unless progress.respond_to?(:call)

      callback = progress_callback(:mcmc, state, lambda do |*args|
        result = progress.call(*args)
        stopped = true if result == :stop
        result
      end)
    end
    Enumerator.new do |stream|
      loop do
        Raw.mcmcrun(state, log_density, callback)
        rows, _, report = Raw.mcmcresults(state)
        stream << [MCMCSample.new(rows.map { |row| row.take(size) }, rows.map(&:last)), report]
        break if stopped || !Raw.mcmcrestart(state, epochs)
      end
    end
  end
end
