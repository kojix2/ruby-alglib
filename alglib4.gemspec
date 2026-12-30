# frozen_string_literal: true

require_relative 'lib/alglib/version'

upstream = Alglib::UPSTREAM_VERSION
vendor_files = File.readlines(File.join(__dir__, "data/alglib-#{upstream}-files.txt"), chomp: true)

Gem::Specification.new do |spec|
  spec.name          = 'alglib4'
  spec.version       = Alglib::VERSION
  spec.authors       = ['kojix2']
  spec.email         = ['2xijok@gmail.com']

  spec.summary       = 'ALGLIB for Ruby'
  spec.description   = 'ALGLIB wrapper for Ruby'
  spec.homepage      = 'https://github.com/kojix2/ruby-alglib'
  
  # The ruby-alglib source is MIT licensed. 
  # The alglib4 gem bundles ALGLIB Free Edition and is distributed under GPL 2+.
  spec.license       = 'GPL-2.0-or-later'

  spec.files         = Dir['ext/alglib/bindings/**/*.{cpp,hpp,inc}', 'lib/**/*.rb', 'docs/**/*.md',
                           'examples/**/*.rb', 'examples/README.md'] +
                       %w[ext/alglib/extconf.rb ext/alglib/upstream_fixes.rb LICENSE README.md] +
                       vendor_files.map { |file| "vendor/alglib/#{upstream}/#{file}" }
  spec.require_paths = ['lib']
  spec.extensions    = ['ext/alglib/extconf.rb']

  spec.required_ruby_version = '>= 3.1'

  spec.add_dependency 'rice', '~> 4.12'
end
