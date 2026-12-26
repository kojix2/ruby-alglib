# frozen_string_literal: true

require 'mkmf-rice'
require 'fileutils'
require 'pathname'
require 'shellwords'
require_relative '../../lib/alglib/version'

bindings = File.join(__dir__, 'bindings')
upstream = File.expand_path("../../vendor/alglib/#{Alglib::UPSTREAM_VERSION}/src", __dir__)
abort 'ALGLIB sources are missing. Run bundle exec rake ext:alglib first.' unless File.file?(File.join(upstream, 'ap.cpp'))

sources = Dir.glob([File.join(bindings, '**', '*.cpp'), File.join(upstream, '*.cpp')]).sort
if Alglib::UPSTREAM_VERSION == '4.08.0'
  # The Gaussian MCMC move permits one independent walker. The main loop's
  # assertion requires two even though it already handles a one-walker group.
  original = File.join(upstream, 'statistics.cpp')
  assertion = 'ae_assert(state->popwidth>=2, "MCMC: integrity check 238039 failed", _state);'
  replacement = 'ae_assert(state->popwidth>=2||(state->proposalkind==4&&state->popwidth==1), ' \
                '"MCMC: integrity check 238039 failed", _state);'
  source = File.binread(original)
  abort 'Could not locate the ALGLIB 4.08.0 Gaussian MCMC assertion' unless source.include?(assertion)

  corrected = File.expand_path('alglib_statistics.cpp')
  File.binwrite(corrected, source.sub(assertion, replacement))
  sources[sources.index(original)] = corrected
end
$srcs = sources.map { |source| File.basename(source) }
duplicates = $srcs.tally.select { |_, count| count > 1 }.keys
abort "C++ source basenames must be unique: #{duplicates.join(', ')}" unless duplicates.empty?

# mkmf emits one object per basename and locates the original files through VPATH.
relative = ->(path) { Pathname(path).relative_path_from(Pathname.pwd).to_s }
$VPATH.concat(sources.map { |source| relative.call(File.dirname(source)) }.uniq)
$INCFLAGS += [bindings, upstream].map { |path| " -I#{Shellwords.escape(relative.call(path))}" }.join
$CXXFLAGS += ' -MMD -MP'

# A reconfiguration can relocate sources while keeping their object basenames.
FileUtils.rm_f($srcs.map { |source| File.basename(source, '.cpp') + '.d' })
create_makefile('alglib/native')
File.open('Makefile', 'a') do |file|
  file.puts '', '$(OBJS): Makefile', '-include $(OBJS:.o=.d)'
end
