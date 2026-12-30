# frozen_string_literal: true

require 'rubygems/package'
require 'tmpdir'
require_relative '../lib/alglib/version'

abort 'Usage: ruby script/check_gem.rb GEM_FILE [LOCAL_DEPENDENCY_GEM ...]' if ARGV.empty?

file, *dependencies = ARGV.map { |path| File.expand_path(path) }
package = Gem::Package.new(file)
package.verify
spec = package.spec
unless spec.name == 'alglib4' && spec.version.to_s == Alglib::VERSION
  abort "Expected alglib4 #{Alglib::VERSION}, got #{spec.full_name}"
end

upstream = Alglib::UPSTREAM_VERSION
manifest = File.join(__dir__, "../data/alglib-#{upstream}-files.txt")
vendor_files = File.readlines(manifest, chomp: true).map { |path| "vendor/alglib/#{upstream}/#{path}" }
examples = Dir['examples/**/*.rb', 'examples/README.md', base: File.expand_path('..', __dir__)]
missing = (vendor_files + examples + %w[LICENSE]) - package.contents
abort "Missing gem files:\n#{missing.join("\n")}" unless missing.empty?

Dir.mktmpdir('alglib gem check-') do |directory|
  environment = { 'GEM_HOME' => directory, 'GEM_PATH' => directory, 'RUBYOPT' => nil }
  gemrc = File.join(directory, 'gemrc')
  File.write(gemrc, ":install_extension_in_lib: false\n")
  installer = [RbConfig.ruby, '-rrubygems/gem_runner', '-e', 'Gem::GemRunner.new.run(ARGV)', '--',
               'install', '--no-document', '--config-file', gemrc]
  dependencies.each do |dependency|
    system(environment, *installer, '--local', dependency, chdir: directory, exception: true)
  end
  install_mode = dependencies.empty? ? [] : ['--local']
  system(environment, *installer, *install_mode, file, chdir: directory, exception: true)

  smoke_test = <<~'RUBY'
    gem 'alglib4', ARGV.fetch(0)
    require 'alglib'
    spec = Gem.loaded_specs.fetch('alglib4')
    entrypoint = File.join(spec.full_gem_path, 'lib', 'alglib.rb')
    abort 'Ruby loaded alglib from outside the installed gem' unless $LOADED_FEATURES.include?(entrypoint)

    actual, report = Alglib.solve_linear([[3, 1], [1, 2]], [9, 8])
    abort 'Installed gem failed the dense solve smoke test' unless actual == [2.0, 3.0] && report.terminationtype == 1
    puts "alglib4 #{Alglib::VERSION} passed the clean-install check on Ruby #{RUBY_VERSION}"
  RUBY
  system(environment, RbConfig.ruby, '-e', smoke_test, spec.version.to_s, chdir: directory, exception: true)
end
