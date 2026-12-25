# frozen_string_literal: true

%w[colorize fileutils].each do |lib|
  begin
    require lib
  rescue LoadError
    warn "Install the #{lib} gem:\n $ (sudo) gem install #{lib}"
    exit 1
  end
end

require 'rake/clean'
require 'etc'
require 'shellwords'

# Maximum number of parallel compile jobs. GCC/MSVC can need a couple of GB per
# C++20 translation unit, and an over-subscribed build is a classic source of
# compiler crashes. PINS_MAX_CORE (or JOBS) caps it; 16 by default.
def pins_jobs
  cap = ENV['PINS_MAX_CORE'].to_i
  cap = 16 if cap <= 0
  n = ENV['JOBS'].to_i
  n = Etc.nprocessors if n <= 0
  [n, cap].min
end


# Avoid removing files named "core" from vendored headers.
CLEAN.clear_exclude.exclude { |fn| fn.pathmap('%f').downcase == 'core' }

config_paths = [
  File.expand_path('../Rakefile_configure.rb', __dir__),
  File.expand_path('../../Rakefile_configure.rb', __dir__)
]
config_file = config_paths.find { |path| File.exist?(path) }

if config_file
  require config_file
else
  COMPILE_DEBUG      = false
  COMPILE_DYNAMIC    = false
  COMPILE_EXECUTABLE = true
end

# MSYS2 non si riconosce dal solo RUBY_PLATFORM: a seconda del pacchetto ruby
# vale "x86_64-pc-msys", "x64-mingw-ucrt" o "x86_64-w64-mingw32", e in qualche
# installazione contiene "linux", nel qual caso il ramo /linux|cygwin/ scattava
# per primo e la build si dichiarava Linux pur usando il toolchain MinGW.
# MSYSTEM e' esportata da MSYS2 in ogni sua shell, quindi la si guarda prima;
# MSYSTEM=MSYS e' la shell POSIX e NON va trattata come MinGW.
OS = if %w(UCRT64 MINGW64 MINGW32 CLANG64 CLANG32 CLANGARM64).include?(ENV['MSYSTEM'].to_s.upcase) then :mingw
     else
       case RUBY_PLATFORM
       when /darwin/ then :mac
       when /msys/ then :mingw
       when /linux|cygwin/ then :linux
       else :win
       end
     end

PROJECT_ROOT = File.expand_path(__dir__)
BUILD_DIR    = File.join(PROJECT_ROOT, 'build')
INSTALL_DIR  = File.join(PROJECT_ROOT, 'lib')
BIN_DIR      = File.join(PROJECT_ROOT, 'bin')
ALLOW_NETWORK_FETCH = ENV.fetch('NETWORK_FETCH', 'ON').match?(/\A(1|on|true|yes)\z/i)

CMAKE_BUILD_PARALLEL_ARGS = begin
  if OS == :win
    ['--parallel']
  else
    ['--parallel', pins_jobs.to_s]
  end
end

def cmake_bool(value)
  value ? 'ON' : 'OFF'
end

def build_configuration
  COMPILE_DEBUG ? 'Debug' : 'Release'
end

def command_string(*cmd)
  cmd.flatten.map { |part| Shellwords.escape(part.to_s) }.join(' ')
end

def yellow_sh(*cmd)
  puts command_string(*cmd).yellow
  sh(*cmd)
end

def debug_build_dir
  File.join(PROJECT_ROOT, 'build-debug')
end

def configure_args(enable_tests: false, build_dir: BUILD_DIR, build_type_override: nil, enable_sanitizers: false)
  [
    'cmake',
    '-G', 'Ninja',
    '-S', PROJECT_ROOT,
    '-B', build_dir,
    "-DCMAKE_BUILD_TYPE:STRING=#{build_type_override || build_configuration}",
    "-DCMAKE_INSTALL_PREFIX:PATH=#{INSTALL_DIR}",
    '-DCMAKE_INSTALL_LIBDIR:PATH=lib',
    '-DCMAKE_INSTALL_INCLUDEDIR:PATH=include',
    "-DBUILD_SHARED_LIBS:BOOL=#{cmake_bool(COMPILE_DYNAMIC)}",
    "-DBUILD_TESTING:BOOL=#{cmake_bool(enable_tests)}",
    '-DSPLINES_BUILD_BENCHMARKS:BOOL=OFF',
    '-DSPLINES_INSTALL:BOOL=ON',
    '-DSPLINES_UPDATE_3RDPARTY:BOOL=OFF',
    '-DSPLINES_COLLECT_DEPENDENCIES:BOOL=OFF',
    '-DSPLINES_POPULATE_TOOLBOX:BOOL=OFF',
    "-DSPLINES_ALLOW_NETWORK_FETCH:BOOL=#{cmake_bool(ALLOW_NETWORK_FETCH)}",
    "-DGENERIC_CONTAINER_ALLOW_NETWORK_FETCH:BOOL=#{cmake_bool(ALLOW_NETWORK_FETCH)}",
    '-DUTILS_UPDATE_3RDPARTY:BOOL=OFF',
    "-DSPLINES_ENABLE_SANITIZERS:BOOL=#{cmake_bool(enable_sanitizers)}"
  ]
end

def cmake_build_args(target, build_dir: BUILD_DIR, config: build_configuration)
  [
    'cmake', '--build', build_dir,
    '--config', config,
    '--target', target,
    *CMAKE_BUILD_PARALLEL_ARGS
  ]
end

def configure(enable_tests: false, build_dir: BUILD_DIR, build_type_override: nil, enable_sanitizers: false)
  FileUtils.mkdir_p(build_dir)
  yellow_sh(*configure_args(
    enable_tests: enable_tests,
    build_dir: build_dir,
    build_type_override: build_type_override,
    enable_sanitizers: enable_sanitizers
  ))
end

desc 'default task: build library only'
task default: :build

desc 'reset git repository and remove ignored files'
task :git_clean do
  sh 'git reset --hard'
  sh 'git clean -d -x -f'
end

desc 'build and install the Splines library only, without tests or benchmarks'
task :build do
  puts "Build library only (#{OS})".green
  configure(enable_tests: false)
  yellow_sh(*cmake_build_args('install'))
end

desc 'build and run Splines tests'
task :run do
  puts 'Build and run tests'.green
  configure(enable_tests: true)
  yellow_sh(*cmake_build_args('Splines_all_tests'))
  yellow_sh('ctest', '--test-dir', BUILD_DIR, '--build-config', build_configuration, '--output-on-failure')
end

desc 'alias for run'
task test: :run

desc 'debug build with AddressSanitizer + UndefinedBehaviorSanitizer, then run all tests'
task :debug do
  dbg_dir = debug_build_dir
  puts "Debug build with sanitizers (#{OS})".green
  configure(
    enable_tests: true,
    build_dir: dbg_dir,
    build_type_override: 'Debug',
    enable_sanitizers: true
  )
  yellow_sh(*cmake_build_args('Splines_all_tests', build_dir: dbg_dir, config: 'Debug'))
  yellow_sh('ctest', '--test-dir', dbg_dir, '--build-config', 'Debug', '--output-on-failure')
end

desc 'alias for debug (compile with AddressSanitizer/UndefinedBehaviorSanitizer and run tests)'
task sanitizer: :debug

desc 'remove generated files'
task :clean do
  FileUtils.rm_rf(BUILD_DIR)
  FileUtils.rm_rf(debug_build_dir)
  FileUtils.rm_rf(INSTALL_DIR)
  FileUtils.rm_rf(BIN_DIR)
  FileUtils.rm_rf(File.join(PROJECT_ROOT, 'lib3rd'))
end

%i[osx linux mingw win].each do |platform|
  task "clean_#{platform}" => :clean
  task "build_#{platform}" => :build
end

desc 'build source/binary packages with CPack'
task :cpack do
  configure(enable_tests: false) unless Dir.exist?(BUILD_DIR)
  yellow_sh('cmake', '--build', BUILD_DIR, '--config', build_configuration, '--target', 'package')
end

# ----------------------------------------------------------------------------
# Documentation (doc_generate/: Doxygen -> doxysphinx -> Sphinx, see
# doc_generate/README-DOC.md). The tools come from the conda environment
# `doxygen-doc` (doc_generate/doxygen-doc-env.yml); DOC_CONDA_ENV overrides its
# name. If doxysphinx is already on PATH (environment active) it is used
# directly.
# ----------------------------------------------------------------------------
DOC_DIR       = File.join(PROJECT_ROOT, 'doc_generate')
DOC_BUILD_DIR = File.join(DOC_DIR, 'build')
DOC_HTML_DIR  = File.join(DOC_BUILD_DIR, 'html')
DOC_SITE_DIR  = File.join(PROJECT_ROOT, 'docs')

def tool_on_path?(name)
  ENV.fetch('PATH', '').split(File::PATH_SEPARATOR).any? do |dir|
    exe = File.join(dir, name)
    File.file?(exe) && File.executable?(exe)
  end
end

def doc_make_command
  make = ['make', 'html', "BUILD_DIR=#{DOC_BUILD_DIR}"]
  return make if tool_on_path?('doxysphinx')

  conda = ENV['CONDA_EXE']
  conda = 'conda' if conda.nil? || conda.empty?
  env   = ENV.fetch('DOC_CONDA_ENV', 'doxygen-doc')
  [conda, 'run', '--no-capture-output', '-n', env, *make]
end

def doc_warning_count(log)
  return 0 unless File.exist?(log)

  File.readlines(log).count { |l| l.include?('warning:') }
end

desc 'build the documentation (Doxygen + doxysphinx + Sphinx) in doc_generate/build/html'
task :doc do
  abort 'doxygen not found: install it (e.g. brew install doxygen) and retry'.red unless tool_on_path?('doxygen')
  Dir.chdir(DOC_DIR) { yellow_sh(*doc_make_command) }
  index = File.join(DOC_HTML_DIR, 'index.html')
  abort "Sphinx produced no #{index}".red unless File.exist?(index)
  %w[doxygen_warnings.log doxygen2_warnings.log].each do |name|
    n = doc_warning_count(File.join(DOC_DIR, name))
    puts "#{name}: #{n} warning(s)".send(n.zero? ? :green : :yellow)
  end
  puts "Documentation: #{index}".green
end

desc 'build the documentation and copy it into docs/ (published web pages)'
task doc_install: :doc do
  FileUtils.mkdir_p(DOC_SITE_DIR)
  # replace the old site, keeping .nojekyll (needed by GitHub Pages)
  Dir.children(DOC_SITE_DIR).each do |entry|
    next if entry == '.nojekyll'

    FileUtils.rm_rf(File.join(DOC_SITE_DIR, entry))
  end
  FileUtils.cp_r(File.join(DOC_HTML_DIR, '.'), DOC_SITE_DIR)
  FileUtils.touch(File.join(DOC_SITE_DIR, '.nojekyll'))
  puts "Documentation updated in #{DOC_SITE_DIR}".green
end

desc 'remove the generated documentation in doc_generate/ (docs/ is left alone)'
task :doc_clean do
  %w[build doxygen doxygen2].each { |d| FileUtils.rm_rf(File.join(DOC_DIR, d)) }
end

CLEAN.include './**/*.o', './**/*.obj', './bin/**/example*', './build', './build-debug'
CLOBBER.include
