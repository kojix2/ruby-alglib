# frozen_string_literal: true

require 'mkmf'

# Rice relies on transitive includes that libc++ 23 removed. Include these
# headers before mkmf-rice checks whether rice/rice.hpp compiles.
# https://github.com/ruby-rice/rice/issues/408
$CXXFLAGS += ' -include algorithm -include exception'
require 'mkmf-rice'
require 'fileutils'
require 'pathname'
require 'shellwords'
require_relative '../../lib/alglib/version'
require_relative 'upstream_fixes'

bindings = File.join(__dir__, 'bindings')
upstream = File.expand_path("../../vendor/alglib/#{Alglib::UPSTREAM_VERSION}/src", __dir__)
abort 'ALGLIB sources are missing. Run bundle exec rake ext:alglib first.' unless File.file?(File.join(upstream, 'ap.cpp'))

sources = Dir.glob([File.join(bindings, '**', '*.cpp'), File.join(upstream, '*.cpp')]).sort

AlglibUpstreamFixes.apply(sources, upstream, Alglib::UPSTREAM_VERSION)
$srcs = sources.map { |source| File.basename(source) }
duplicates = $srcs.tally.select { |_, count| count > 1 }.keys
abort "C++ source basenames must be unique: #{duplicates.join(', ')}" unless duplicates.empty?

# mkmf emits one object per basename and locates the original files through VPATH.
relative = ->(path) { Pathname(path).relative_path_from(Pathname.pwd).to_s }
$VPATH.concat(sources.map { |source| relative.call(File.dirname(source)) }.uniq)
$INCFLAGS += [bindings, upstream].map { |path| " -I#{Shellwords.escape(relative.call(path))}" }.join
$CXXFLAGS += ' -MMD -MP'
# Ruby includes windows.h through Rice. Omit dialog macros such as rad1 that
# collide with ALGLIB declarations.
$defs << '-DWIN32_LEAN_AND_MEAN' if Gem.win_platform?

source_list = '.alglib-native-sources'
previous_paths = if File.file?(source_list)
                   File.readlines(source_list, chomp: true).to_h { |path| [File.basename(path, '.cpp'), path] }
                 else
                   {}
                 end

# VPATH can resolve an unchanged basename to a different source file.
sources.each do |source|
  basename = File.basename(source, '.cpp')
  FileUtils.rm_f(["#{basename}.o", "#{basename}.d"]) unless previous_paths[basename] == source
end
File.write(source_list, sources.join("\n") + "\n")

create_makefile('alglib/native')

# Adding a binding changes the link inputs without changing compiler settings.
configuration = '.alglib-native-configuration'
compiler_settings = File.readlines('Makefile').reject { |line| line.match?(/\A(?:VPATH|ORIG_SRCS|SRCS|OBJS)\s*=/) }.join
File.write(configuration, compiler_settings) unless File.file?(configuration) && File.read(configuration) == compiler_settings

File.open('Makefile', 'a') do |file|
  file.puts '', "$(OBJS): #{configuration}", '-include $(OBJS:.o=.d)'
end
