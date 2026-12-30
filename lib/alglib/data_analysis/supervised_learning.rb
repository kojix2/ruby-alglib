# frozen_string_literal: true

module Alglib
  LogisticRegressionReport = Struct.new(:terminationtype, :details)

  PredictionErrors = Struct.new(:rms, :mean_absolute, :mean_relative, :classification, :cross_entropy)

  module Samples
    def self.build(features, targets, width, classes, sparse: false)
      if sparse && features.is_a?(Raw::SparseMatrix)
        raise ArgumentError, 'wrong feature count' unless features.columns == width

        count = features.rows
      else
        rows = Arguments.matrix!(features, 'features', columns: width)
        count = rows.size
      end
      if classes
        targets = ArrayInput.array(targets)
        raise ArgumentError, 'expected one label per row' unless targets.is_a?(Array) && targets.size == count

        indices = classes.each_with_index.to_h
        targets = targets.map { |label| indices.fetch(label) { raise ArgumentError, 'unknown class' } }
      else
        targets = Arguments.vector!(targets, 'targets', size: count)
      end
      return rows.zip(targets).map { |row, y| [*row, y] } if rows

      entries = Alglib.sparse_entries(features)
      targets.each_with_index { |y, i| entries << [i, width, y] unless y.zero? }
      Alglib.sparse_from_entries(count, width + 1, entries)
    end
  end
  private_constant :Samples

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
      Samples.build(features, targets, @features, classes)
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

    # Restore a predictor and its class labels from a trusted snapshot produced by #to_h.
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
        predictor = { mlp: NeuralNetwork, knn: NearestNeighbors, df: RandomForest, mlpe: NeuralEnsemble }.fetch(type)
        predictor.new(Raw.public_send("#{type}unserialize", data), features, classes: labels)
      end
    end

    # Return one predicted label or scalar per input row, preserving row order.
    def predict_many(rows)
      Arguments.matrix!(rows, 'features', columns: @features).map { |row| predict(row) }
    end

    # Return the most likely original label for a classifier or a scalar for a regressor.
    def predict(features)
      result = call(features)
      return result if classes.nil?

      classes.fetch(result.each_index.max_by { |index| result[index] })
    end
  end

  class NearestNeighbors < Predictor
    # Return a new predictor. Other users of the original index keep their settings.
    def with_neighbors(count, epsilon: 0.0)
      Arguments.integer!(count, 'neighbors', min: 1)
      epsilon = Arguments.nonnegative!(epsilon, 'epsilon')
      copy = Raw.knnunserialize(Raw.knnserialize(@model))
      Raw.knnrewritekeps(copy, count, epsilon)
      NearestNeighbors.new(copy, @features, classes: classes)
    end

    # Compute all prediction errors in a single pass over the evaluation data.
    def errors(features, targets)
      report = Raw.knnallerrors(@model, evaluation_samples(features, targets))
      PredictionErrors.new(report.rmserror, report.avgerror, report.avgrelerror,
                           classes && report.relclserror, classes && report.avgce)
    end
  end

  class RandomForest < Predictor
    # Compress this forest in place and return the compression ratio.
    def compress!
      Raw.dfbinarycompression(@model)
    end
  end

  class LinearRegression < Predictor
    attr_reader :coefficients

    def initialize(model, features)
      super(model, features)
      @coefficients = Raw.lrunpack(model).freeze
    end
  end

  # Build a predictor from a vector of slopes followed by the intercept.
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
  #
  # @example Predict from a single feature
  #   model, report = Alglib.fit_linear_regression([[0], [1], [2], [3]], [1, 3, 5, 7])
  #   model.predict([4]).round # => 9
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

  # Fit a multinomial classifier using one Ruby label per row. Return the predictor and report.
  def self.fit_logistic_regression(features, labels)
    samples, classes = classification_samples(features, labels)
    status, model, details = Raw.mnltrainh(samples, classes.size)
    report = LogisticRegressionReport.new(status, details)
    [model && Predictor.new(model, samples.first.size - 1, classes: classes), report]
  end

  # Train a forest for regression or classification. Return the predictor and the training report.
  def self.fit_random_forest(features, targets, task: :regression, trees: 100, seed: nil,
                             importance: nil, subsample: nil, variables: nil, split: :best)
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
    strength = { random: 0, midpoint: 1, best: 2 }.fetch(split) { raise ArgumentError, 'unknown forest split' }
    Raw.dfbuildersetrdfsplitstrength(builder, strength)
    case variables
    when nil, :auto then Raw.dfbuildersetrndvarsauto(builder)
    when Float, Rational
      ratio = Arguments.in_range!(variables, 0..1, 'variables')
      Raw.dfbuildersetrndvarsratio(builder, Arguments.positive!(ratio, 'variables'))
    else
      Raw.dfbuildersetrndvars(builder, Arguments.integer!(variables, 'variables', min: 1))
    end
    Raw.dfbuildersetseed(builder, Seeds.native(seed))
    Raw.dfbuildersetdataset(builder, samples, classes ? classes.size : 1)
    model, report = Raw.dfbuilderbuildrandomforest(builder, trees)
    [model && RandomForest.new(model, samples.first.size - 1, classes: classes), report]
  end

  # Build a nearest-neighbor regressor or classifier. Return the predictor and report.
  #
  # @example Keep symbol labels
  #   model, report = Alglib.fit_knn([[0], [2], [4]], [:a, :a, :b], task: :classification, neighbors: 1)
  #   model.predict([3.8]) # => :b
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
    [model && NearestNeighbors.new(model, samples.first.size - 1, classes: classes), report]
  end

  # Compute the leading discriminant direction or the full basis of directions as columns.
  def self.fisher_discriminant(features, labels, full: false)
    samples, classes = classification_samples(features, labels)
    Arguments.boolean!(full, 'full')
    full ? Raw.fisherldan(samples, classes.size) : Raw.fisherlda(samples, classes.size)
  end

  DecisionSplit = Struct.new(:threshold, :classes, :left_probabilities, :right_probabilities, :entropy)

  SplitErrors = Struct.new(:threshold, :rms, :cv_rms, :values, :labels)

  # Return a split threshold, training and cross-validation errors and sorted samples, or nil if no split
  # exists.
  def self.decision_split_errors(values, labels)
    values = Arguments.vector!(values, 'values')
    samples, classes = classification_samples(values.map { |v| [v] }, labels)
    code, threshold, rms, cv, sorted, indices = Raw.dsoptimalsplit2fast(values, samples.map(&:last), classes.size)
    SplitErrors.new(threshold, rms, cv, sorted, indices.map { |i| classes.fetch(i) }) if code.positive?
  end

  # Find a binary split and return its threshold, class probabilities and entropy, or nil if no split
  # exists.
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
    labels = ArrayInput.array(labels)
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
