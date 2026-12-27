# frozen_string_literal: true

require 'alglib'

module AlglibYard
  MANUAL = 'https://www.alglib.net/translator/man/manual.cpp.html'
  RAW_GUIDE = '{file:docs/raw-api.md Raw API guide}'
  REPOSITORY = 'https://github.com/kojix2/ruby-alglib'

  def self.register_native_api
    upstream = Hash.new { |entries, path| entries[path] = [] }
    File.readlines(File.expand_path('../data/api_bindings.tsv', __dir__), chomp: true).drop(1).each do |row|
      kind, name, paths = row.split("\t", 4)
      anchor = "#{kind == 'type' ? 'struct' : 'sub'}_#{name}"
      paths.split(',').each { |path| upstream[path] << "[#{name}](#{MANUAL}##{anchor})" }
    end

    raw = YARD::CodeObjects::ModuleObject.new(YARD::Registry.at('Alglib'), :Raw)
    raw.docstring = <<~DOC
      Low-level Ruby bindings for ALGLIB #{Alglib::UPSTREAM_VERSION}.

      This reference lists the methods and types registered by the native extension.
      Ruby reflection reports variable arguments for many Rice bindings. See the
      #{RAW_GUIDE} for Ruby signatures, array shapes, and callback contracts,
      and follow the C++ reference links for algorithm details.
    DOC

    register_namespace(Alglib::Raw, raw, upstream, binding_sources)
  end

  def self.binding_sources
    revision = ENV.fetch('GITHUB_SHA', 'main')
    sources = {}
    Dir.glob('ext/alglib/bindings/**/*.{cpp,hpp,inc}').each do |file|
      File.foreach(file).with_index(1) do |line, number|
        name = line[/\.define_module_function\(\s*"(\w+)"/, 1]
        sources[name.to_sym] ||= "#{REPOSITORY}/blob/#{revision}/#{file}#L#{number}" if name
      end
    end
    sources
  end
  private_class_method :binding_sources

  def self.register_namespace(runtime, document, upstream, sources = {})
    singleton_methods = runtime.singleton_methods(false)
    singleton_methods.sort.each do |name|
      register_method(document, name, :class, runtime.method(name), upstream, sources[name])
    end

    instance_methods = runtime.public_instance_methods(false)
    instance_methods -= singleton_methods unless runtime.is_a?(Class)
    instance_methods.sort.each do |name|
      register_method(document, name, :instance, runtime.instance_method(name), upstream)
    end
    if runtime.is_a?(Class) && runtime.private_instance_methods(false).include?(:initialize)
      register_method(document, :new, :class, runtime.instance_method(:initialize), upstream)
    end

    runtime.constants(false).sort.each do |name|
      type = runtime.const_get(name, false)
      next unless type.is_a?(Module) && type.name == "#{runtime.name}::#{name}"

      object_class = type.is_a?(Class) ? YARD::CodeObjects::ClassObject : YARD::CodeObjects::ModuleObject
      nested = object_class.new(document, name)
      nested.docstring = description('Native ALGLIB type.', upstream[nested.path])
      register_namespace(type, nested, upstream)
    end
  end
  private_class_method :register_namespace

  def self.register_method(document, name, scope, callable, upstream, source = nil)
    method = YARD::CodeObjects::MethodObject.new(document, name, scope)
    arity = callable.arity
    argument_count = arity.negative? ? -arity - 1 : arity
    method.parameters = Array.new(argument_count) { |index| ["arg#{index + 1}", nil] }
    method.parameters << ['*args', nil] if arity.negative?

    links = upstream[method.path]
    links = upstream[document.path] if links.empty?
    summary = description('Native ALGLIB binding.', links)
    summary += "\n\n[Ruby binding source](#{source})." if source
    method.docstring = summary
  end
  private_class_method :register_method

  def self.description(summary, links)
    reference = "\n\nALGLIB C++ reference: #{links.join(', ')}." unless links.empty?
    "#{summary} See the #{RAW_GUIDE}.#{reference}"
  end
  private_class_method :description

  # The guides use relative Markdown links so that they also work on GitHub.
  module GuideLinks
    def htmlify(text, markup = options.markup)
      html = super
      file = options.file
      return html unless file && markup == :markdown

      html.gsub(/href="([^"#?:]+\.md)(?:#([^"]+))?"/) do |attribute|
        filename, anchor = Regexp.last_match.captures
        path = File.expand_path(filename, File.dirname(file.filename))
        target = options.files.find { |candidate| File.expand_path(candidate.filename) == path }
        target ? %(href="#{url_for_file(target, guide_anchor(target, anchor))}") : attribute
      end
    end

    private

    def guide_anchor(target, anchor)
      return unless anchor

      # The built-in Markdown renderer preserves case and uses underscores in heading IDs.
      headings = html_markup_markdown(target.contents).scan(/<h[1-6] id="([^"]+)"/).flatten
      headings.find { |id| id.downcase.tr('_', '-') == anchor } || anchor
    end
  end
end

YARD::Parser::SourceParser.after_parse_list { AlglibYard.register_native_api }
YARD::Templates::Helpers::HtmlHelper.prepend(AlglibYard::GuideLinks)
