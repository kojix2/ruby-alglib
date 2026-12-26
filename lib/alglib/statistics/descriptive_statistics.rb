# frozen_string_literal: true

module Alglib
  def self.rank_data(matrix, ...)
    raise ArgumentError, 'matrix must be an array of rows' unless matrix.is_a?(Array)

    Raw.rankdata(matrix.map(&:dup), ...)
  end

  def self.rank_data_centered(matrix, ...)
    raise ArgumentError, 'matrix must be an array of rows' unless matrix.is_a?(Array)

    Raw.rankdatacentered(matrix.map(&:dup), ...)
  end
end
