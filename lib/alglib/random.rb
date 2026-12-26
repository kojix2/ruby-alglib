# frozen_string_literal: true

module Alglib
  def self.random_normal(count = nil)
    state = Raw.hqrndrandomize
    return Raw.hqrndnormal(state) if count.nil?

    Raw.hqrndnormalv(state, count)
  end
end
