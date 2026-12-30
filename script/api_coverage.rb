# frozen_string_literal: true

require 'strscan'
require 'zip'
require_relative 'workflow_coverage'

class ApiCoverage
  BINDINGS = File.expand_path('../data/api_bindings.tsv', __dir__)
  TABLE_COLUMNS = %w[item upstream_name manual_anchor headers status ruby_api test].freeze

  def initialize(archive)
    @manual = {}
    @headers = Hash.new { |entries, key| entries[key] = [] }
    read_archive(archive)
    @bindings = self.class.read_bindings
  end

  def self.read_bindings
    bindings = {}
    File.readlines(BINDINGS, chomp: true).drop(1).each do |row|
      kind, name, paths, test = row.split("\t", 4)
      raise "invalid API mapping: #{row}" unless %w[function type].include?(kind) && name && paths && test
      raise "duplicate API mapping: #{name}" if bindings.key?([kind, name])

      bindings[[kind, name]] = [paths, test]
    end
    bindings
  end

  def write(output)
    output.puts TABLE_COLUMNS.join("\t")
    (@manual.keys | @headers.keys).sort.each do |key|
      anchor = @manual[key]
      headers = @headers.fetch(key, [])
      names, test = @bindings[key]
      status = if names
                 'binding-recorded'
               elsif anchor.nil? || headers.empty?
                 'scope-review'
               else
                 'unmapped'
               end
      output.puts [*key, anchor, headers.join(','), status, names, test].join("\t")
    end
  end

  def verify
    missing = (@manual.keys & @headers.keys) - @bindings.keys
    unless missing.empty?
      names = missing.sort.map { |kind, name| "#{kind} #{name}" }
      raise "Missing Ruby bindings for #{names.length} documented public API entries:\n#{names.join("\n")}"
    end

    @bindings.each do |(kind, name), (paths, test)|
      key = [kind, name]
      unless @manual.key?(key) && @headers.key?(key)
        raise "ALGLIB #{kind} #{name} must appear in both the reference and public headers"
      end
      test.split(',').each do |file|
        unless File.file?(File.expand_path("../test/#{file}", __dir__))
          raise "missing test #{file} for #{name}"
        end
      end

      paths.split(',').each do |path|
        receiver, separator, method = path.partition(/[.#]/)
        if separator == '#'
          raise "missing Ruby instance method #{path} for #{name}" unless constant(receiver).public_method_defined?(method)
        elsif separator == '.'
          raise "missing Ruby method #{path} for #{name}" unless constant(receiver).respond_to?(method)
        else
          constant(receiver)
        end
      end
    end
    workflows = @bindings.values.flat_map { |paths, _| paths.split(',') }.grep(/\AAlglib\./).uniq
    missing = Alglib.singleton_methods(false).map { |name| "Alglib.#{name}" } - workflows
    raise "Missing Ruby workflow mappings: #{missing.sort.join(', ')}" unless missing.empty?

    puts WorkflowCoverage.new(@bindings).summary
    puts "Checked #{workflows.size} public Alglib methods"
    puts "Checked #{@bindings.size} API mappings against the ALGLIB archive and loaded extension"
  end

  private

  def read_archive(archive)
    raise "ALGLIB archive missing at #{archive}. Run rake ext:alglib first." unless File.file?(archive)

    Zip::File.open(archive) do |zip|
      manual = zip.read('alglib-cpp/manual.cpp.html')
      manual.scan(/<a name=['"]((sub|struct)_([a-zA-Z0-9_]+))['"]/) do |anchor, prefix, name|
        @manual[[prefix == 'sub' ? 'function' : 'type', name]] = anchor
      end
      zip.glob('alglib-cpp/src/*.h').each { |header| index_header(header.name, header.get_input_stream.read) }
    end
  end

  def index_header(path, source)
    name = File.basename(path)
    public_namespaces(source).each do |body|
      functions = body.scan(/^(?:[a-zA-Z_]\w*(?:::\w+)*[ \t*&]+)+([a-zA-Z_]\w*)[ \t]*\(/).flatten
      types = body.scan(/^(?:class|struct)[ \t]+([a-zA-Z]\w*)/).flatten
      functions.uniq.each { |symbol| @headers[['function', symbol]] |= [name] }
      types.uniq.each { |symbol| @headers[['type', symbol]] |= [name] }
    end
  end

  # The generated C++ headers separate alglib's public interface from alglib_impl.
  # Header-only names are audit candidates since some are implementation helpers.
  def public_namespaces(source)
    source = source.gsub(%r{/\*.*?\*/|//[^\r\n]*}m, '').delete("\r")
    scanner = StringScanner.new(source)
    result = []
    while scanner.scan_until(/^\s*namespace[ \t]+alglib\s*\{/)
      start = scanner.pos
      depth = 1
      until depth.zero?
        raise 'unterminated namespace alglib in a public header' unless scanner.scan_until(/[{}]/)

        depth += scanner.matched == '{' ? 1 : -1
      end
      result << source.byteslice(start...scanner.pos)
    end
    result
  end

  def constant(path)
    path.split('::').reduce(Object) { |scope, name| scope.const_get(name, false) }
  end
end
