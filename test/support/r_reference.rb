# frozen_string_literal: true

require 'json'
require 'open3'
require 'tmpdir'

module RReference
  DRIVER = File.expand_path('r_reference.R', __dir__)
  NONFINITE = { 'NaN' => Float::NAN, 'Inf' => Float::INFINITY, '-Inf' => -Float::INFINITY }.freeze

  class Error < StandardError; end

  module_function

  def evaluate(code, **variables)
    input = JSON.generate(code: code, variables: variables.transform_values { |value| encode(value) })
    Dir.mktmpdir('alglib-r-') do |directory|
      result = File.join(directory, 'result.json')
      stdout, stderr, status = Open3.capture3('Rscript', '--vanilla', DRIVER, result, stdin_data: input)
      warn "R code:\n#{code}\n#{stdout}#{stderr}" if ENV['DEBUG_R']
      unless status.success? && File.file?(result)
        raise Error, "R reference failed (#{status})\n#{stderr}#{stdout}\nR code:\n#{code}"
      end

      decode(JSON.parse(File.read(result)))
    end
  rescue Errno::ENOENT => error
    raise Error, "Cannot run the R reference: #{error.message}"
  end

  def encode(value)
    case value
    when Complex
      { '$complex' => [encode(value.real), encode(value.imag)] }
    when Float
      value.finite? ? value : { '$number' => value.to_s.sub('Infinity', 'Inf') }
    when Array
      if value.none?(Array)
        { '$vector' => value.map { |element| encode(element) } }
      elsif value.all?(Array) && value.map(&:size).uniq.one?
        { '$matrix' => value.map { |row| row.map { |element| encode(element) } } }
      else
        { '$list' => value.map { |element| encode(element) } }
      end
    else
      value
    end
  end

  def decode(value)
    case value
    when Array
      value.map { |element| decode(element) }
    when Hash
      return NONFINITE.fetch(value.fetch('$number')) if value.key?('$number')
      return Complex(*decode(value.fetch('$complex'))) if value.key?('$complex')

      value.transform_values { |element| decode(element) }
    else
      value
    end
  end
end
