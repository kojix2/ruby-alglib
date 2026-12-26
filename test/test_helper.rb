# frozen_string_literal: true

$LOAD_PATH.unshift File.expand_path('../lib', __dir__)
require 'alglib'
require 'test-unit'
require_relative 'support/r_reference'

DELTA = 1e-5
