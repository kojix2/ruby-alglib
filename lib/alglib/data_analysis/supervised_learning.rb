# frozen_string_literal: true

module Alglib
  LogisticRegressionReport = Struct.new(:terminationtype, :details)

  class Predictor
    attr_reader :classes

    def initialize(model, features, classes: nil)
      @model = model
      @features = features
      @classes = classes&.dup&.freeze
    end

    # A classifier returns probabilities in classes order. A regressor
    # returns the predicted scalar.
    def call(features)
      features = Arguments.vector!(features, 'features', size: @features)
      result = @model.call(features)
      result = result.first if classes.nil? && result.is_a?(Array)
      finite = result.is_a?(Array) ? result.all?(&:finite?) : result.finite?
      raise FloatDomainError, 'prediction produced a nonfinite value' unless finite

      result
    end

    def predict(features)
      result = call(features)
      return result if classes.nil?

      classes.fetch(result.each_index.max_by { |index| result[index] })
    end
  end

  class LinearRegression < Predictor
    attr_reader :coefficients

    def initialize(model, features)
      super(model, features)
      @coefficients = Raw.lrunpack(model).freeze
    end
  end

  # Coefficients are stored in feature order, followed by the intercept.
  def self.fit_linear_regression(features, targets, intercept: true)
    Arguments.boolean!(intercept, 'intercept')
    samples = regression_samples(features, targets)
    model, report = intercept ? Raw.lrbuild(samples) : Raw.lrbuildz(samples)
    [model && LinearRegression.new(model, samples.first.size - 1), report]
  end

  def self.fit_logistic_regression(features, labels)
    samples, classes = classification_samples(features, labels)
    status, model, details = Raw.mnltrainh(samples, classes.size)
    report = LogisticRegressionReport.new(status, details)
    [model && Predictor.new(model, samples.first.size - 1, classes: classes), report]
  end

  def self.fit_random_forest(features, targets, task: :regression, trees: 100, seed: nil)
    samples, classes = training_samples(features, targets, task)
    Arguments.integer!(trees, 'trees', min: 1)
    builder = Raw.dfbuildercreate
    Raw.dfbuildersetseed(builder, Seeds.native(seed))
    Raw.dfbuildersetdataset(builder, samples, classes ? classes.size : 1)
    model, report = Raw.dfbuilderbuildrandomforest(builder, trees)
    [model && Predictor.new(model, samples.first.size - 1, classes: classes), report]
  end

  # Supports one regression output or a classification target, with up
  # to two hidden layers. Use [] for a network with no hidden layers.
  def self.fit_neural_network(features, targets, task: :regression, hidden: [4], restarts: 1,
                              step_tolerance: 1e-8, max_iterations: 200)
    samples, classes = training_samples(features, targets, task)
    unless hidden.is_a?(Array) && hidden.size <= 2
      raise ArgumentError, 'hidden must contain at most two layer sizes'
    end

    hidden.each { |size| Arguments.integer!(size, 'hidden layer size', min: 1) }
    Arguments.integer!(restarts, 'restarts', min: 0)
    step_tolerance = Arguments.nonnegative!(step_tolerance, 'step_tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    inputs = samples.first.size - 1
    outputs = classes ? classes.size : 1
    trainer = classes ? Raw.mlpcreatetrainercls(inputs, outputs) : Raw.mlpcreatetrainer(inputs, outputs)
    create = classes ? "mlpcreatec#{hidden.size}" : "mlpcreate#{hidden.size}"
    network = Raw.public_send(create, inputs, *hidden, outputs)
    Raw.mlpsetdataset(trainer, samples)
    Raw.mlpsetcond(trainer, step_tolerance, max_iterations)
    report = Raw.mlptrainnetwork(trainer, network, restarts)
    [report.success? ? Predictor.new(network, inputs, classes: classes) : nil, report]
  end

  def self.training_samples(features, targets, task)
    case task
    when :regression then [regression_samples(features, targets), nil]
    when :classification then classification_samples(features, targets)
    else raise ArgumentError, 'task must be :regression or :classification'
    end
  end
  private_class_method :training_samples

  def self.regression_samples(features, targets)
    features = Arguments.matrix!(features, 'features')
    targets = Arguments.vector!(targets, 'targets', size: features.size)
    features.zip(targets).map { |row, target| [*row, target] }
  end
  private_class_method :regression_samples

  def self.classification_samples(features, labels)
    features = Arguments.matrix!(features, 'features')
    unless labels.is_a?(Array) && labels.size == features.size && labels.none?(&:nil?)
      raise ArgumentError, 'labels must provide one class per feature row'
    end

    classes = labels.uniq
    raise ArgumentError, 'classification requires at least two classes' if classes.size < 2

    indices = classes.each_with_index.to_h
    [features.zip(labels).map { |row, label| [*row, indices.fetch(label)] }, classes]
  end
  private_class_method :classification_samples
end
