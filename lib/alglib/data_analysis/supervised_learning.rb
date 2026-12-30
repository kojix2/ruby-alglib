# frozen_string_literal: true

module Alglib
  LogisticRegressionReport = Struct.new(:terminationtype, :details)

  PredictionErrors = Struct.new(:rms, :mean_absolute, :mean_relative, :classification, :cross_entropy)

  class Predictor
    MODEL_TYPES = { Raw::LinearModel => :lr, Raw::LogitModel => :mnl, Raw::KNNModel => :knn,
                    Raw::DecisionForest => :df, Raw::MultilayerPerceptron => :mlp, Raw::MLPEnsemble => :mlpe }.freeze
    private_constant :MODEL_TYPES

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

    def evaluation_samples(features, targets)
      rows = Arguments.matrix!(features, 'features', columns: @features)
      if classes
        unless targets.is_a?(Array) && targets.size == rows.size
          raise ArgumentError, 'expected one label per row'
        end
        indices = classes.each_with_index.to_h
        targets = targets.map { |label| indices.fetch(label) { raise ArgumentError, 'unknown class' } }
      else
        targets = Arguments.vector!(targets, 'targets', size: rows.size)
      end
      rows.zip(targets).map { |row, y| [*row, y] }
    end
    private :evaluation_samples

    # Compute errors on a held-out set in the original label space.
    def errors(features, targets)
      samples = evaluation_samples(features, targets)
      prefix = MODEL_TYPES.fetch(@model.class)
      metrics = %w[rmserror avgerror avgrelerror]
      metrics += %w[relclserror avgce] if classes
      PredictionErrors.new(*metrics.map { |name| Raw.public_send("#{prefix}#{name}", @model, samples) })
    end

    # Keep Ruby labels alongside the native model. Coefficients suffice for regression.
    def to_h
      type = MODEL_TYPES.fetch(@model.class)
      data = case type
             when :lr then Raw.lrunpack(@model)
             when :mnl then Raw.mnlunpack(@model).first
             else Raw.public_send("#{type}serialize", @model)
             end
      { type: type, features: @features, classes: classes, data: data }
    end

    def self.from_h(attributes)
      type = attributes.fetch(:type)
      raise ArgumentError, 'unknown predictor type' unless MODEL_TYPES.value?(type)

      features = Arguments.integer!(attributes.fetch(:features), 'features', min: 1)
      labels = attributes.fetch(:classes)
      data = attributes.fetch(:data)
      case type
      when :lr then Alglib.linear_model(data)
      when :mnl then Alglib.logistic_model(data, classes: labels)
      else
        predictor = type == :mlp ? NeuralNetwork : Predictor
        predictor.new(Raw.public_send("#{type}unserialize", data), features, classes: labels)
      end
    end

    def predict_many(rows)
      Arguments.matrix!(rows, 'features', columns: @features).map { |row| predict(row) }
    end

    def predict(features)
      result = call(features)
      return result if classes.nil?

      classes.fetch(result.each_index.max_by { |index| result[index] })
    end
  end

  class NeuralNetwork < Predictor
    # Derivatives of total loss with respect to all trainable parameters.
    def loss_derivatives(features, targets, hessian: false, loss: :squared)
      samples = evaluation_samples(features, targets)
      Arguments.boolean!(hessian, 'hessian')
      case loss
      when :squared
        hessian ? Raw.mlphessianbatch(@model, samples) : Raw.mlpgradbatch(@model, samples)
      when :natural
        hessian ? Raw.mlphessiannbatch(@model, samples) : Raw.mlpgradnbatch(@model, samples)
      else raise ArgumentError, 'unknown loss'
      end
    end

    # Refit each fold using the same network architecture. Preserve this model.
    def cross_validate(features, targets, folds: 5, decay: 0.001, restarts: 1)
      samples = evaluation_samples(features, targets)
      Arguments.integer!(folds, 'folds', min: 2)
      raise ArgumentError, 'folds exceeds sample count' if folds > samples.size

      decay = Arguments.nonnegative!(decay, 'decay')
      Arguments.integer!(restarts, 'restarts', min: 1)
      status, training, validation = Raw.mlpkfoldcvlm(@model, samples, folds, decay, restarts)
      [status.positive? ? validation : nil, training]
    end
  end

  class LinearRegression < Predictor
    attr_reader :coefficients

    def initialize(model, features)
      super(model, features)
      @coefficients = Raw.lrunpack(model).freeze
    end
  end

  def self.linear_model(coefficients)
    coefficients = Arguments.vector!(coefficients, 'coefficients')
    raise ArgumentError, 'expected slopes followed by an intercept' if coefficients.size < 2

    LinearRegression.new(Raw.lrpack(coefficients), coefficients.size - 1)
  end

  # One row per non-reference class. The last class is the reference.
  def self.logistic_model(coefficients, classes:)
    coefficients = Arguments.matrix!(coefficients, 'coefficients')
    unless classes.is_a?(Array) && classes.size == coefficients.size + 1 && classes.uniq == classes && classes.none?(&:nil?)
      raise ArgumentError, 'expected one distinct label per class'
    end
    Predictor.new(Raw.mnlpack(coefficients), coefficients.first.size - 1, classes: classes)
  end

  # Coefficients are stored in feature order, followed by the intercept.
  def self.fit_linear_regression(features, targets, intercept: true, deviations: nil)
    Arguments.boolean!(intercept, 'intercept')
    samples = regression_samples(features, targets)
    if deviations.nil?
      model, report = intercept ? Raw.lrbuild(samples) : Raw.lrbuildz(samples)
    else
      deviations = Arguments.vector!(deviations, 'deviations', size: samples.size)
      raise ArgumentError, 'deviations must be positive' unless deviations.all?(&:positive?)

      model, report = intercept ? Raw.lrbuilds(samples, deviations) : Raw.lrbuildzs(samples, deviations)
    end
    [model && LinearRegression.new(model, samples.first.size - 1), report]
  end

  def self.fit_logistic_regression(features, labels)
    samples, classes = classification_samples(features, labels)
    status, model, details = Raw.mnltrainh(samples, classes.size)
    report = LogisticRegressionReport.new(status, details)
    [model && Predictor.new(model, samples.first.size - 1, classes: classes), report]
  end

  def self.fit_random_forest(features, targets, task: :regression, trees: 100, seed: nil,
                             importance: nil, subsample: nil, variables: nil)
    samples, classes = training_samples(features, targets, task)
    Arguments.integer!(trees, 'trees', min: 1)
    builder = Raw.dfbuildercreate
    case importance
    when nil then nil
    when :none then Raw.dfbuildersetimportancenone(builder)
    when :gini then Raw.dfbuildersetimportancetrngini(builder)
    when :oob_gini then Raw.dfbuildersetimportanceoobgini(builder)
    when :permutation then Raw.dfbuildersetimportancepermutation(builder)
    else raise ArgumentError, 'unknown feature importance method'
    end
    unless subsample.nil?
      fraction = Arguments.in_range!(subsample, 0..1, 'subsample')
      Raw.dfbuildersetsubsampleratio(builder, Arguments.positive!(fraction, 'subsample'))
    end
    unless variables.nil?
      Raw.dfbuildersetrndvars(builder, Arguments.integer!(variables, 'variables', min: 1))
    end
    Raw.dfbuildersetseed(builder, Seeds.native(seed))
    Raw.dfbuildersetdataset(builder, samples, classes ? classes.size : 1)
    model, report = Raw.dfbuilderbuildrandomforest(builder, trees)
    [model && Predictor.new(model, samples.first.size - 1, classes: classes), report]
  end

  # Supports one regression output or a classification target, with up
  # to two hidden layers. Use [] for a network with no hidden layers.
  def self.fit_neural_network(features, targets, task: :regression, hidden: [4], restarts: 1,
                              step_tolerance: 1e-8, max_iterations: 200, ensemble: nil, decay: nil)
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
    Raw.mlpsetdecay(trainer, Arguments.nonnegative!(decay, 'decay')) unless decay.nil?
    if ensemble.nil?
      report = Raw.mlptrainnetwork(trainer, network, restarts)
    else
      Arguments.integer!(ensemble, 'ensemble', min: 1)
      network = Raw.mlpecreatefromnetwork(network, ensemble)
      report = Raw.mlptrainensemblees(trainer, network, restarts)
    end
    predictor = ensemble.nil? ? NeuralNetwork : Predictor
    [report.success? ? predictor.new(network, inputs, classes: classes) : nil, report]
  end

  def self.fit_knn(features, targets, neighbors: 5, task: :regression, distance: :euclidean, epsilon: 0.0)
    samples, classes = training_samples(features, targets, task)
    Arguments.integer!(neighbors, 'neighbors', min: 1)
    epsilon = Arguments.nonnegative!(epsilon, 'epsilon')
    norm = %i[chebyshev manhattan euclidean].index(distance)
    raise ArgumentError, 'unknown distance metric' unless norm

    builder = Raw.knnbuildercreate
    Raw.knnbuildersetnorm(builder, norm)
    if classes
      Raw.knnbuildersetdatasetcls(builder, samples, classes.size)
    else
      Raw.knnbuildersetdatasetreg(builder, samples)
    end
    model, report = Raw.knnbuilderbuildknnmodel(builder, neighbors, epsilon)
    [model && Predictor.new(model, samples.first.size - 1, classes: classes), report]
  end

  def self.fisher_discriminant(features, labels, full: false)
    samples, classes = classification_samples(features, labels)
    Arguments.boolean!(full, 'full')
    full ? Raw.fisherldan(samples, classes.size) : Raw.fisherlda(samples, classes.size)
  end

  DecisionSplit = Struct.new(:threshold, :classes, :left_probabilities, :right_probabilities, :entropy)

  def self.decision_split(values, labels)
    values = Arguments.vector!(values, 'values')
    samples, classes = classification_samples(values.map { |v| [v] }, labels)
    raise ArgumentError, 'expected two classes' unless classes.size == 2

    code, threshold, a, b, c, d, entropy = Raw.dsoptimalsplit2(values, samples.map(&:last))
    DecisionSplit.new(threshold, classes, [a, b], [c, d], entropy) if code.positive?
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
