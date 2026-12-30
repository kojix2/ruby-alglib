# frozen_string_literal: true

module Alglib
  class NeuralEnsemble < Predictor
    # Return the number of input features and output units, in that order.
    def dimensions = Raw.mlpeproperties(@model)

    # Return true for an ensemble with softmax outputs.
    def classifier? = Raw.mlpeissoftmax(@model)
  end

  class NeuralNetwork < Predictor
    # Measure prediction errors on a dense or sparse feature matrix and matching targets.
    def errors(features, targets)
      return super unless features.is_a?(Raw::SparseMatrix)

      samples = Samples.build(features, targets, @features, classes, sparse: true)
      metrics = %w[rmserror avgerror avgrelerror]
      metrics += %w[relclserror avgce] if classes
      PredictionErrors.new(*metrics.map { |name| Raw.public_send("mlp#{name}sparse", @model, samples) })
    end

    # Evaluate a neuron activation and its first two derivatives. Choose :linear, :tanh, :gaussian or :ex.
    def self.activation(value, kind: :tanh)
      code = { linear: 0, tanh: 1, gaussian: 2, ex: 3 }.fetch(kind) { raise ArgumentError, 'unknown activation' }
      Raw.mlpactivationfunction(Arguments.number!(value, 'value'), code)
    end

    # Return layer sizes in order, including the input and output layers.
    def layers
      Array.new(Raw.mlpgetlayerscount(@model)) { |i| Raw.mlpgetlayersize(@model, i) }
    end

    # Return true for a network with softmax outputs.
    def classifier? = Raw.mlpissoftmax(@model)

    # Count trainable weights and thresholds.
    def weight_count = Raw.mlpgetweightscount(@model)

    # Return an independent snapshot in layer order, indexed by destination neuron.
    def parameters
      sizes = layers
      connections = (1...sizes.length).map do |layer|
        Array.new(sizes[layer]) do |i|
          activation, threshold = Raw.mlpgetneuroninfo(@model, layer, i)
          weights = Array.new(sizes[layer - 1]) { |j| Raw.mlpgetweight(@model, layer - 1, j, layer, i) }
          { activation: activation, threshold: threshold, weights: weights }
        end
      end
      inputs = Array.new(Raw.mlpgetinputscount(@model)) { |i| Raw.mlpgetinputscaling(@model, i) }
      outputs = Array.new(Raw.mlpgetoutputscount(@model)) { |i| Raw.mlpgetoutputscaling(@model, i) }
      { layers: connections, input_scaling: inputs, output_scaling: outputs }
    end

    # Return a copy with the supplied neuron weights, thresholds, activation types and scaling pairs.
    def with_parameters(layers:, input_scaling:, output_scaling:)
      copy = Raw.mlpcopy(@model)
      sizes = self.layers
      unless layers.is_a?(Array) && layers.size == sizes.size - 1
        raise ArgumentError, 'expected one row per non-input layer'
      end
      layers.each_with_index do |neurons, layer|
        raise ArgumentError, 'wrong neuron count' unless neurons.is_a?(Array) && neurons.size == sizes[layer + 1]

        neurons.each_with_index do |node, i|
          activation = Arguments.integer!(node.fetch(:activation), 'activation', min: -5)
          raise ArgumentError, 'unknown activation' unless [-5, 0, 1, 2, 3].include?(activation)

          threshold = Arguments.number!(node.fetch(:threshold), 'threshold')
          Raw.mlpsetneuroninfo(copy, layer + 1, i, activation, threshold)
          weights = Arguments.vector!(node.fetch(:weights), 'weights', size: sizes[layer])
          weights.each_with_index { |w, j| Raw.mlpsetweight(copy, layer, j, layer + 1, i, w) }
        end
      end
      inputs = Arguments.matrix!(input_scaling, 'input_scaling', rows: sizes.first, columns: 2)
      outputs = Arguments.matrix!(output_scaling, 'output_scaling', rows: sizes.last, columns: 2)
      inputs.each_with_index { |pair, i| Raw.mlpsetinputscaling(copy, i, *pair) }
      outputs.each_with_index { |pair, i| Raw.mlpsetoutputscaling(copy, i, *pair) }
      NeuralNetwork.new(copy, @features, classes: classes)
    end

    # Return total half squared error, or the network's natural loss when requested.
    def loss(features, targets, natural: false)
      Arguments.boolean!(natural, 'natural')
      samples = Samples.build(features, targets, @features, classes, sparse: !natural)
      return Raw.mlperrorsparse(@model, samples) if samples.is_a?(Raw::SparseMatrix)

      natural ? Raw.mlperrorn(@model, samples) : Raw.mlperror(@model, samples)
    end

    # Derivatives of total loss with respect to all trainable parameters.
    def loss_derivatives(features, targets, hessian: false, loss: :squared)
      Arguments.boolean!(hessian, 'hessian')
      samples = Samples.build(features, targets, @features, classes, sparse: !hessian && loss == :squared)
      return Raw.mlpgradbatchsparse(@model, samples) if samples.is_a?(Raw::SparseMatrix)

      case loss
      when :squared
        hessian ? Raw.mlphessianbatch(@model, samples) : Raw.mlpgradbatch(@model, samples)
      when :natural
        hessian ? Raw.mlphessiannbatch(@model, samples) : Raw.mlpgradnbatch(@model, samples)
      else raise ArgumentError, 'unknown loss'
      end
    end

    # Refit each fold using the same network architecture. Preserve this model.
    def cross_validate(features, targets, folds: 5, decay: 0.001, restarts: 1, method: :lm)
      samples = evaluation_samples(features, targets)
      Arguments.integer!(folds, 'folds', min: 2)
      raise ArgumentError, 'folds exceeds sample count' if folds > samples.size

      decay = Arguments.nonnegative!(decay, 'decay')
      Arguments.integer!(restarts, 'restarts', min: 1)
      case method
      when :lm then status, training, validation = Raw.mlpkfoldcvlm(@model, samples, folds, decay, restarts)
      when :lbfgs then status, training, validation = Raw.mlpkfoldcvlbfgs(@model, samples, folds, decay, restarts, 1e-8, 200)
      else raise ArgumentError, 'expected :lm or :lbfgs'
      end
      [status.positive? ? validation : nil, training]
    end
  end

  # Supports one regression output or a classification target, with up
  # to two hidden layers. Use [] for a network with no hidden layers.
  def self.fit_neural_network(features, targets, task: :regression, hidden: [4], restarts: 1,
                              step_tolerance: 1e-8, max_iterations: 200, ensemble: nil, decay: nil,
                              method: :default, output_bounds: nil, validation: nil)
    if features.is_a?(Raw::SparseMatrix)
      raise ArgumentError, 'sparse training requires the default trainer' unless method == :default
      raise ArgumentError, 'unknown task' unless %i[regression classification].include?(task)

      inputs = features.columns
      if task == :classification
        targets = ArrayInput.array(targets)
        unless targets.is_a?(Array) && targets.none?(&:nil?) && targets.uniq.size >= 2
          raise ArgumentError, 'classification requires at least two classes'
        end
        classes = targets.uniq
      end
      samples = Samples.build(features, targets, inputs, classes, sparse: true)
    else
      samples, classes = training_samples(features, targets, task)
      inputs = samples.first.size - 1
    end
    unless hidden.is_a?(Array) && hidden.size <= 2
      raise ArgumentError, 'hidden must contain at most two layer sizes'
    end

    hidden.each { |size| Arguments.integer!(size, 'hidden layer size', min: 1) }
    Arguments.integer!(restarts, 'restarts', min: 0)
    step_tolerance = Arguments.nonnegative!(step_tolerance, 'step_tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    outputs = classes ? classes.size : 1
    decay = Arguments.nonnegative!(decay, 'decay') unless decay.nil?
    if method != :default && restarts.zero?
      raise ArgumentError, 'this training method requires at least one restart'
    end
    network = build_network(inputs, outputs, hidden, classes, output_bounds)
    predictor = ensemble.nil? ? NeuralNetwork : NeuralEnsemble
    unless ensemble.nil?
      Arguments.integer!(ensemble, 'ensemble', min: 1)
      network = Raw.mlpecreatefromnetwork(network, ensemble)
    end
    if !validation.nil? && (ensemble || method != :early_stopping)
      raise ArgumentError, 'validation requires a single network and :early_stopping'
    end

    if method == :default
      trainer = classes ? Raw.mlpcreatetrainercls(inputs, outputs) : Raw.mlpcreatetrainer(inputs, outputs)
      if samples.is_a?(Raw::SparseMatrix)
        Raw.mlpsetsparsedataset(trainer, samples)
      else
        Raw.mlpsetdataset(trainer, samples)
      end
      Raw.mlpsetcond(trainer, step_tolerance, max_iterations)
      Raw.mlpsetdecay(trainer, decay) if decay
      report = if ensemble
                 Raw.mlptrainensemblees(trainer, network, restarts)
               else
                 Raw.mlptrainnetwork(trainer, network, restarts)
               end
      success = report.success?
    else
      args = [network, samples, decay || 0.001, restarts]
      case method
      when :lm
        status, report, oob = ensemble ? Raw.mlpebagginglm(*args) : Raw.mlptrainlm(*args)
      when :lbfgs
        args.push(step_tolerance, max_iterations)
        status, report, oob = ensemble ? Raw.mlpebagginglbfgs(*args) : Raw.mlptrainlbfgs(*args)
      when :early_stopping
        if ensemble
          status, report = Raw.mlpetraines(*args)
        else
          unless validation.is_a?(Array) && validation.size == 2
            raise ArgumentError, 'expected validation: [features, targets]'
          end
          valid = Samples.build(*validation, inputs, classes)
          status, report = Raw.mlptraines(network, samples, valid, decay || 0.001, restarts)
        end
      else raise ArgumentError, 'unknown training method'
      end
      success = status.positive? && report.success?
    end
    result = [success ? predictor.new(network, inputs, classes: classes) : nil, report]
    result << oob if oob
    result
  end

  def self.build_network(inputs, outputs, hidden, classes, bounds)
    layers = [inputs, *hidden, outputs]
    if bounds.nil?
      return Raw.public_send("mlpcreate#{'c' if classes}#{hidden.size}", *layers)
    end
    unless classes.nil? && bounds.is_a?(Array) && bounds.size == 2 && !bounds.compact.empty?
      raise ArgumentError, 'output_bounds requires regression and [lower, upper]'
    end

    lo, hi = bounds.map { |v| v.nil? ? nil : Arguments.number!(v, 'bound') }
    if lo && hi
      raise ArgumentError, 'expected increasing bounds' unless lo < hi

      Raw.public_send("mlpcreater#{hidden.size}", *layers, lo, hi)
    else
      Raw.public_send("mlpcreateb#{hidden.size}", *layers, lo || hi, lo ? 1.0 : -1.0)
    end
  end
  private_class_method :build_network
end
