# frozen_string_literal: true

module Alglib
  PCA = Struct.new(:variances, :components)
  KMeans = Struct.new(:centers, :assignments)
  HierarchicalClustering = Struct.new(:assignments, :dendrogram_nodes)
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
      Arguments.vector!(features, 'features', size: @features)
      result = @model.call(features)
      classes.nil? && result.is_a?(Array) ? result.first : result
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

  def self.pca_build_basis(...) = Raw.pcabuildbasis(...)

  # Components are columns, in decreasing order of variance.
  def self.pca(observations, components: nil)
    if observations.is_a?(Raw::SparseMatrix)
      Arguments.integer!(components, 'components', min: 1)
      basis = Raw.pcatruncatedsubspacesparse(observations, components)
    else
      Arguments.matrix!(observations, 'observations')
      if components.nil?
        basis = Raw.pcabuildbasis(observations)
      else
        Arguments.integer!(components, 'components', min: 1)
        basis = Raw.pcatruncatedsubspace(observations, components)
      end
    end
    PCA.new(basis.fetch('s2'), basis.fetch('v'))
  end

  # Coefficients are stored in feature order, followed by the intercept.
  def self.fit_linear_regression(features, targets, intercept: true)
    Arguments.boolean!(intercept, 'intercept')
    samples = Arguments.samples!(features, targets)
    model, report = intercept ? Raw.lrbuild(samples) : Raw.lrbuildz(samples)
    [LinearRegression.new(model, features.first.size), report]
  end

  def self.fit_logistic_regression(features, labels)
    samples, classes = classification_samples(features, labels)
    status, model, details = Raw.mnltrainh(samples, classes.size)
    report = LogisticRegressionReport.new(status, details)
    [model && Predictor.new(model, features.first.size, classes: classes), report]
  end

  def self.fit_random_forest(features, targets, task: :regression, trees: 100, seed: nil)
    samples, classes = training_samples(features, targets, task)
    Arguments.integer!(trees, 'trees', min: 1)
    builder = Raw.dfbuildercreate
    Raw.dfbuildersetseed(builder, Arguments.native_seed(seed))
    Raw.dfbuildersetdataset(builder, samples, classes ? classes.size : 1)
    model, report = Raw.dfbuilderbuildrandomforest(builder, trees)
    [Predictor.new(model, features.first.size, classes: classes), report]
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
    Arguments.nonnegative!(step_tolerance, 'step_tolerance')
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    inputs = features.first.size
    outputs = classes ? classes.size : 1
    trainer = classes ? Raw.mlpcreatetrainercls(inputs, outputs) : Raw.mlpcreatetrainer(inputs, outputs)
    create = classes ? "mlpcreatec#{hidden.size}" : "mlpcreate#{hidden.size}"
    network = Raw.public_send(create, inputs, *hidden, outputs)
    Raw.mlpsetdataset(trainer, samples)
    Raw.mlpsetcond(trainer, step_tolerance, max_iterations)
    report = Raw.mlptrainnetwork(trainer, network, restarts)
    [Predictor.new(network, inputs, classes: classes), report]
  end

  def self.k_means(points, clusters:, seed: nil, restarts: 1, max_iterations: 0)
    Arguments.integer!(restarts, 'restarts', min: 1)
    Arguments.integer!(max_iterations, 'max_iterations', min: 0)
    state = clusterizer(points, clusters)
    Raw.clusterizersetseed(state, Arguments.native_seed(seed))
    Raw.clusterizersetkmeanslimits(state, restarts, max_iterations)
    report = Raw.clusterizerrunkmeans(state, clusters)
    result = KMeans.new(report.c, report.cidx) if report.terminationtype.positive?
    [result, report]
  end

  def self.hierarchical_clustering(points, clusters:, linkage: :complete)
    algorithm = { complete: 0, single: 1, average: 2, weighted: 3, ward: 4 }.fetch(linkage) do
      raise ArgumentError, 'unknown linkage method'
    end
    state = clusterizer(points, clusters)
    Raw.clusterizersetahcalgo(state, algorithm)
    report = Raw.clusterizerrunahc(state)
    return [nil, report] unless report.terminationtype.positive?

    [HierarchicalClustering.new(*Raw.clusterizergetkclusters(report, clusters)), report]
  end

  def self.clusterizer(points, clusters)
    Arguments.matrix!(points, 'points')
    Arguments.integer!(clusters, 'clusters', min: 1)
    raise ArgumentError, 'clusters cannot exceed the number of points' if clusters > points.size

    state = Raw.clusterizercreate
    Raw.clusterizersetpoints(state, points)
    state
  end
  private_class_method :clusterizer

  def self.training_samples(features, targets, task)
    case task
    when :regression then [Arguments.samples!(features, targets), nil]
    when :classification then classification_samples(features, targets)
    else raise ArgumentError, 'task must be :regression or :classification'
    end
  end
  private_class_method :training_samples

  def self.classification_samples(features, labels)
    Arguments.matrix!(features, 'features')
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
