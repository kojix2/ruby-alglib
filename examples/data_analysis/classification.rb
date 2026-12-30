# frozen_string_literal: true

require 'alglib'

features = [[0], [1], [2], [8], [9], [10]]
labels = %i[low low low high high high]
model, = Alglib.fit_knn(features, labels, task: :classification, neighbors: 3)
raise 'Could not build the classifier' unless model

# Class probabilities are in the order given by model.classes.
probabilities = model.classes.zip(model.call([8.5])).to_h
predictions = model.predict_many([[1.5], [8.5]])
raise 'Incorrect classes' unless predictions == %i[low high] && probabilities.fetch(:high) == 1.0

p probabilities
p predictions
