# frozen_string_literal: true

require 'bundler/gem_tasks'
require 'rake/testtask'
require 'rake/extensiontask'
require_relative 'script/alglib_source'

Rake::TestTask.new(:test) do |t|
  t.libs << 'test'
  t.libs << 'lib'
  t.test_files = FileList['test/**/*_test.rb']
end

desc 'Run standalone examples that need only alglib4'
task :examples do
  scripts = FileList['examples/**/*.rb'].exclude('examples/numo/**/*.rb').sort
  abort 'No example scripts found' if scripts.empty?

  scripts.each { |script| ruby '-Ilib', script }
  puts "Ran #{scripts.size} examples"
end

task build: :compile

extension = Rake::ExtensionTask.new('native') do |ext|
  ext.ext_dir = 'ext/alglib'
  ext.lib_dir = 'lib/alglib'
  ext.source_pattern = 'bindings/**/*.{cpp,hpp,inc}'
  ext.extra_sources = FileList[File.join(AlglibSource::VENDOR, 'src', '*.{cpp,h}')]
end

# Reconfigure when a binding source is added, moved, or removed.
bindings_dirs = Dir.glob('ext/alglib/bindings/**/').map { |dir| dir.delete_suffix('/') }
file File.join(extension.tmp_dir, extension.platform, extension.name, RUBY_VERSION, 'Makefile') =>
  ['ext/alglib', *bindings_dirs, File.join(AlglibSource::VENDOR, 'src'), 'lib/alglib/version.rb', 'ext/alglib/upstream_fixes.rb']

namespace :ext do
  desc 'Download and extract the pinned ALGLIB sources'
  task :alglib do
    AlglibSource.install
  end

  desc 'Remove the extracted upstream ALGLIB sources'
  task :clean_alglib do
    AlglibSource.clean
  end
end

namespace :api do
  desc 'Generate the by-value scalar bindings from the pinned specialfunctions.h'
  task :generate_special_functions do
    require_relative 'script/generate_special_functions'
    GenerateSpecialFunctions.write(AlglibSource.archive)
  end

  desc 'List ALGLIB reference entries and header candidates with their Ruby bindings (TSV)'
  task :coverage do
    require_relative 'script/api_coverage'
    ApiCoverage.new(AlglibSource.archive).write($stdout)
  end

  desc 'Summarize high-level coverage by native function (DETAILS=1 for TSV)'
  task :workflows do
    require_relative 'script/api_coverage'
    report = WorkflowCoverage.new(ApiCoverage.read_bindings)
    ENV['DETAILS'] == '1' ? report.write($stdout) : puts(report.summary)
  end

  desc 'Check that recorded API bindings exist in the pinned upstream release and loaded extension'
  task :check do
    require_relative 'script/api_coverage'
    require_relative 'script/generate_special_functions'
    require 'alglib'
    GenerateSpecialFunctions.verify(AlglibSource.archive)
    ApiCoverage.new(AlglibSource.archive).verify
  end
end
