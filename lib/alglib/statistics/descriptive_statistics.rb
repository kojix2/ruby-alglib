# frozen_string_literal: true

module Alglib
  def self.correlation(x, y, method: :pearson)
    x = Arguments.vector!(x, 'x')
    y = Arguments.vector!(y, 'y', size: x.size)
    case method
    when :pearson then Raw.pearsoncorrelation(x, y)
    when :spearman then Raw.spearmanrankcorrelation(x, y)
    else raise ArgumentError, 'unknown correlation method'
    end
  end

  def self.rank_data(matrix, ...)
    raise ArgumentError, 'matrix must be an array of rows' unless matrix.is_a?(Array)

    Raw.rankdata(matrix.map(&:dup), ...)
  end

  def self.rank_data_centered(matrix, ...)
    raise ArgumentError, 'matrix must be an array of rows' unless matrix.is_a?(Array)

    Raw.rankdatacentered(matrix.map(&:dup), ...)
  end
end
