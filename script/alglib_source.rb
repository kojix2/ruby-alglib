# frozen_string_literal: true

require 'fileutils'
require 'net/http'
require 'tmpdir'
require 'uri'
require 'zip'
require_relative '../lib/alglib/version'

module AlglibSource
  ROOT = File.expand_path('..', __dir__)
  ARCHIVE_NAME = "alglib-#{Alglib::UPSTREAM_VERSION}.cpp.gpl.zip".freeze
  SOURCE_URI = URI("https://www.alglib.net/translator/re/#{ARCHIVE_NAME}").freeze
  VENDOR = File.join(ROOT, 'vendor', 'alglib', Alglib::UPSTREAM_VERSION).freeze
  LICENSES = %w[gpl2.txt gpl3.txt].freeze
  SOURCE_ENTRY = %r{\Aalglib-cpp/src/([a-zA-Z0-9_]+\.(?:cpp|h))\z}

  def self.archive
    cache = ENV.fetch('ALGLIB_CACHE_DIR', File.join(ROOT, '.cache', 'alglib'))
    File.expand_path(ARCHIVE_NAME, cache)
  end

  def self.fetch
    return archive if File.file?(archive)

    response = Net::HTTP.start(SOURCE_URI.host, SOURCE_URI.port, use_ssl: true) { |http| http.get(SOURCE_URI) }
    raise "ALGLIB download failed: #{response.code} #{response.message}" unless response.is_a?(Net::HTTPSuccess)

    cache = File.dirname(archive)
    FileUtils.mkdir_p(cache)
    Dir.mktmpdir('.download-', cache) do |staging|
      downloaded = File.join(staging, ARCHIVE_NAME)
      File.binwrite(downloaded, response.body)
      Zip::File.open(downloaded) { |zip| zip.get_entry('alglib-cpp/src/ap.h') }
      File.rename(downloaded, archive)
    end
    archive
  end

  def self.install
    path = fetch
    return if File.directory?(VENDOR)

    parent = File.dirname(VENDOR)
    FileUtils.mkdir_p(parent)
    Dir.mktmpdir('.extract-', parent) do |staging|
      extracted = File.join(staging, 'alglib')
      sources = File.join(extracted, 'src')
      FileUtils.mkdir_p(sources)
      Zip::File.open(path) do |zip|
        zip.each do |entry|
          match = SOURCE_ENTRY.match(entry.name)
          File.binwrite(File.join(sources, match[1]), entry.get_input_stream.read) if match
        end
        LICENSES.each { |name| File.binwrite(File.join(extracted, name), zip.read("alglib-cpp/#{name}")) }
      end
      raise 'ALGLIB archive is missing its C++ sources' unless File.file?(File.join(sources, 'ap.cpp'))

      begin
        File.rename(extracted, VENDOR)
      rescue Errno::EEXIST, Errno::ENOTEMPTY
        raise unless File.directory?(VENDOR)
      end
    end
  end

  def self.clean
    FileUtils.rm_rf(VENDOR)
  end
end
