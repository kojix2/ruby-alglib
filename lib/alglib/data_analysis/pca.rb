# frozen_string_literal: true

module Alglib
  PCA = Struct.new(:variances, :components)

  # Components are columns, in decreasing order of variance.
  def self.pca(observations, components: nil, output: :array)
    if observations.is_a?(Raw::SparseMatrix)
      Arguments.integer!(components, 'components', min: 1)
      basis = Raw.pcatruncatedsubspacesparse(Arguments.crs!(observations), components)
    else
      observations = Arguments.matrix_input(observations, 'observations')
      if components.nil?
        basis = Raw.pcabuildbasis(observations)
      else
        Arguments.integer!(components, 'components', min: 1)
        basis = Raw.pcatruncatedsubspace(observations, components)
      end
    end
    PCA.new(ArrayInput.output(basis.fetch('s2'), output), ArrayInput.output(basis.fetch('v'), output))
  end
end
