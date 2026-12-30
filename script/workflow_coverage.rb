# frozen_string_literal: true

# Each documented native function has one vote, regardless of overloads,
# number of Ruby entry points or how many solver families share an option.
class WorkflowCoverage
  POLICY = File.expand_path('../data/workflow_coverage.tsv', __dir__)
  CATEGORIES = %w[internal unnecessary excluded].freeze

  def initialize(bindings, policy: File.readlines(POLICY, chomp: true))
    @entries = {}
    bindings.each do |(kind, name), (paths, _)|
      next unless kind == 'function'

      workflows = paths.split(',').reject { |path| path.start_with?('Alglib::Raw.') }
      @entries[name] = workflows.empty? ? ['uncovered', ''] : ['mapped', workflows.join(',')]
    end
    raise 'invalid workflow coverage header' unless policy.first == %w[status reason functions].join("\t")

    policy.drop(1).each do |line|
      status, reason, names, extra = line.split("\t", -1)
      unless CATEGORIES.include?(status) && !reason.to_s.strip.empty? && !names.to_s.strip.empty? && !extra
        raise "invalid workflow classification: #{line}"
      end
      names.split.each do |name|
        raise "unknown native function: #{name}" unless @entries.key?(name)
        raise "already classified or mapped: #{name}" unless @entries[name].first == 'uncovered'

        @entries[name] = [status, reason]
      end
    end
  end

  def write(output)
    output.puts %w[upstream_name status ruby_api_or_reason].join("\t")
    @entries.sort.each { |name, entry| output.puts [name, *entry].join("\t") }
  end

  def summary
    counts = @entries.values.map(&:first).tally
    eligible = @entries.size - counts.fetch('excluded', 0)
    covered = eligible - counts.fetch('uncovered', 0)
    labels = %w[mapped internal unnecessary excluded uncovered].map { |key| "#{key}=#{counts.fetch(key, 0)}" }
    rate = eligible.zero? ? 'n/a' : format('%.2f%%', 100.0 * covered / eligible)
    "Native functions: #{@entries.size} (#{labels.join(', ')})\nWorkflow coverage: #{covered}/#{eligible} (#{rate})"
  end
end
