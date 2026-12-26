# frozen_string_literal: true

require_relative 'lib/alglib/version'

Gem::Specification.new do |spec|
  spec.name          = 'alglib4'
  spec.version       = Alglib::VERSION
  spec.authors       = ['kojix2']
  spec.email         = ['2xijok@gmail.com']

  spec.summary       = 'ALGLIB for Ruby'
  spec.description   = 'ALGLIB wrapper for Ruby'
  spec.homepage      = 'https://github.com/kojix2/ruby-alglib'
  spec.license       = 'GPL-2.0-or-later'

  spec.files         = Dir['ext/alglib/{extconf,upstream_fixes}.rb', 'ext/alglib/bindings/**/*.{cpp,hpp,inc}',
                           "vendor/alglib/#{Alglib::UPSTREAM_VERSION}/src/*.{cpp,h}",
                           "vendor/alglib/#{Alglib::UPSTREAM_VERSION}/*.txt",
                           'lib/**/*.rb', 'docs/**/*.md', 'LICENSE', 'README.md']
  spec.require_paths = ['lib']
  spec.extensions    = ['ext/alglib/extconf.rb']

  spec.required_ruby_version = '>= 3.1'

  spec.add_dependency 'rice', '~> 4.12'
end
