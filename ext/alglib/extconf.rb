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

def corrected_source(sources, upstream, filename)
  original = File.join(upstream, filename)
  corrected = File.expand_path("alglib_#{filename}")
  File.binwrite(corrected, yield(File.binread(original)))
  sources[sources.index(original)] = corrected
end

if Alglib::UPSTREAM_VERSION == '4.08.0'
  # The Gaussian MCMC move permits one independent walker. The main loop's
  # assertion requires two even though it already handles a one-walker group.
  assertion = 'ae_assert(state->popwidth>=2, "MCMC: integrity check 238039 failed", _state);'
  replacement = 'ae_assert(state->popwidth>=2||(state->proposalkind==4&&state->popwidth==1), ' \
                '"MCMC: integrity check 238039 failed", _state);'
  corrected_source(sources, upstream, 'statistics.cpp') do |source|
    abort 'Could not locate the ALGLIB 4.08.0 Gaussian MCMC assertion' unless source.include?(assertion)

    source.sub(assertion, replacement)
  end

  # IDW and RBF expose cross-thread fitting progress. Match that contract
  # while the native fit runs outside Ruby's global VM lock.
  corrected_source(sources, upstream, 'interpolation.cpp') do |source|
    changes = {
      'state->mprogress = (double)(0);' => ['fit_state_store(state->mprogress, 0.0);', 2],
      'state->mprogress = 1.0;' => ['fit_state_store(state->mprogress, 1.0);', 4],
      'result = s->mprogress;' => ['result = fit_state_load(s->mprogress);', 1],
      'rthreadunsafeset(&state->mprogress, boundval(rthreadunsafeget(&state->mprogress, _state)+localprogress, (double)(0), (double)(1), _state), _state);' =>
        ['idw_progress_add(state->mprogress, localprogress);', 1],
      '*progress10000 = 0;' => ['fit_state_store(*progress10000, 0);', 2],
      '*progress10000 = 10000;' => ['fit_state_store(*progress10000, 10000);', 8],
      '*progress10000 = ae_round(rprogress, _state);' => ['fit_state_store(*progress10000, ae_round(rprogress, _state));', 1],
      's->progress10000 = 0;' => ['fit_state_store(s->progress10000, 0);', 2],
      's->terminationrequest = ae_false;' => ['fit_state_store(s->terminationrequest, ae_false);', 2],
      's->terminationrequest = ae_true;' => ['fit_state_store(s->terminationrequest, ae_true);', 1],
      'if( *terminationrequest )' => ['if( fit_state_load(*terminationrequest) )', 2],
      'result = (double)s->progress10000/(double)10000;' => ['result = (double)fit_state_load(s->progress10000)/(double)10000;', 1]
    }
    changes.each do |original, (patched, count)|
      abort 'Could not locate the ALGLIB 4.08.0 IDW and RBF fitting state accesses' unless source.scan(original).size == count

      source.gsub!(original, patched)
    end

    helpers = <<~CPP
      #include <algorithm>
      #include <mutex>
      namespace
      {
      std::mutex fit_state_mutex;

      template <typename State, typename Value>
      void fit_state_store(State &state, Value value)
      {
          const std::lock_guard<std::mutex> lock(fit_state_mutex);
          state = value;
      }

      template <typename State>
      State fit_state_load(const State &state)
      {
          const std::lock_guard<std::mutex> lock(fit_state_mutex);
          return state;
      }

      void idw_progress_add(double &progress, double amount)
      {
          const std::lock_guard<std::mutex> lock(fit_state_mutex);
          progress = std::clamp(progress + amount, 0.0, 1.0);
      }
      }
    CPP
    helpers + source
  end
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
