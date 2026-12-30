# frozen_string_literal: true

module Alglib
  # Compute Pearson correlation or Spearman rank correlation between two equal-length samples.
  def self.correlation(x, y, method: :pearson)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y', size: x.size)
    case method
    when :pearson then Raw.pearsoncorrelation(x, y)
    when :spearman then Raw.spearmanrankcorrelation(x, y)
    else raise ArgumentError, 'unknown correlation method'
    end
  end

  # Rank each row independently from zero, assigning tied values their average rank. Return a copy.
  def self.rank_data(matrix, ...)
    matrix = ArrayInput.array(matrix)
    raise ArgumentError, 'matrix must be an array of rows' unless matrix.is_a?(Array)

    Raw.rankdata(matrix.map(&:dup), ...)
  end

  # Rank each row and subtract its mean rank. Return a copy.
  def self.rank_data_centered(matrix, ...)
    matrix = ArrayInput.array(matrix)
    raise ArgumentError, 'matrix must be an array of rows' unless matrix.is_a?(Array)

    Raw.rankdatacentered(matrix.map(&:dup), ...)
  end
end
