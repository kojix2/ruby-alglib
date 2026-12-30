# frozen_string_literal: true

require 'alglib'
require 'ndav/numo/narray'

# The optional bridge exports a MemoryView. Keep two measurements in rows
# and pass the transpose so each row of the view is an observation.
measurements = Numo::DFloat[[1, 2, 3, 4], [2, 4, 6, 8]]
observations = measurements.transpose
covariance = Alglib.cov_matrix(observations)
raise 'Unexpected covariance' unless (covariance[0][1] - 10.0 / 3).abs < 1e-10

# A borrowed Fiddle view remains usable until the caller releases it.
Fiddle::MemoryView.export(observations) do |view|
  pca = Alglib.pca(view, output: :numo)
  raise 'Expected a single principal direction' unless pca.variances[1].abs < 1e-10

  p pca.variances
end
