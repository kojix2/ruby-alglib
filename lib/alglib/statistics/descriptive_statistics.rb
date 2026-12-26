# frozen_string_literal: true

module Alglib
  def self.rank_data(matrix, ...)
    Raw.rankdata(matrix.map(&:dup), ...)
  end

  def self.rank_data_centered(matrix, ...)
    Raw.rankdatacentered(matrix.map(&:dup), ...)
  end
end
