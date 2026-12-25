##
# PYTHON Wrapper for Splines
#
# License MIT - See LICENSE file
# 2019 Matteo Ragni, Claudio Kerov Ghiglianovich, Enrico Bertolazzi
#

cmake_minimum_required(VERSION 3.28)

project(Splines VERSION 1.0 LANGUAGES CXX)

# -----------------------------------------------------------------------------
# C++ standard
# Splines headers require C++20 (std::span, std::format).
# -----------------------------------------------------------------------------
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# -----------------------------------------------------------------------------
# Python selection
#
# With modern pybind11, PYTHON_EXECUTABLE is ignored because pybind11 uses
# CMake's FindPython backend. Use Python_EXECUTABLE instead.
#
# Recommended configure command:
#   cmake -S . -B build -DPython_EXECUTABLE:FILEPATH="$CONDA_PREFIX/bin/python"
# -----------------------------------------------------------------------------
set(PYBIND11_FINDPYTHON ON CACHE BOOL "Use CMake FindPython backend for pybind11")

if(DEFINED PYTHON_EXECUTABLE AND NOT DEFINED Python_EXECUTABLE)
  set(Python_EXECUTABLE "${PYTHON_EXECUTABLE}" CACHE FILEPATH "Python executable" FORCE)
endif()

if(DEFINED ENV{CONDA_PREFIX} AND NOT DEFINED Python_EXECUTABLE)
  set(Python_EXECUTABLE "$ENV{CONDA_PREFIX}/bin/python" CACHE FILEPATH "Python executable" FORCE)
endif()

find_package(Python COMPONENTS Interpreter Development.Module REQUIRED)
message(STATUS "Python executable: ${Python_EXECUTABLE}")
message(STATUS "Python version:    ${Python_VERSION}")

find_package(pybind11 REQUIRED)

# -----------------------------------------------------------------------------
# Splines library
#
# Build the main project (and its dependencies: GenericContainer, UtilsLite,
# quarticRootsFlocke, ...) from the parent directory and link its target
# Splines::Splines, which carries the include directories, compile definitions
# and transitive libraries.  Linking prebuilt archives by hand missed UtilsLite
# and expected header folders (../lib/include, ../lib3rd/include) that the
# build does not create.
# -----------------------------------------------------------------------------
# The C++ tests of Splines are not built: they are registered only when Splines
# is the top-level project.
if(NOT TARGET Splines::Splines)
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/.." splines_main)
endif()

set(SOURCES
  "src/py-Splines.cc"
  "src/py-CubicSplines.cc"
  "src/py-ConstantSplines.cc"
  "src/py-LinearSplines.cc"
  "src/py-AkimaSplines.cc"
  "src/py-VanLeerSplines.cc"
  "src/py-HermiteSplines.cc"
  "src/py-PchipSplines.cc"
  "src/py-QuinticSplines.cc")

# The C++ library target is already called "Splines": the module target gets a
# different name, while the produced module file (and the import name, fixed by
# PYBIND11_MODULE) stays "Splines".
set(PY_TARGET SplinesPy)
pybind11_add_module(${PY_TARGET} MODULE ${SOURCES} NO_EXTRAS)

target_compile_features(${PY_TARGET} PUBLIC cxx_std_20)
set_target_properties(${PY_TARGET} PROPERTIES
  OUTPUT_NAME Splines
  CXX_STANDARD 20
  CXX_STANDARD_REQUIRED ON
  CXX_EXTENSIONS OFF
  POSITION_INDEPENDENT_CODE ON)

target_include_directories(${PY_TARGET} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")

if(APPLE)
  set_property(TARGET ${PY_TARGET} PROPERTY CXX_VISIBILITY_PRESET default)
endif()

target_link_libraries(${PY_TARGET} PRIVATE Splines::Splines)

# -----------------------------------------------------------------------------
# Install
# -----------------------------------------------------------------------------
set(INSTALL_PREFIX "${CMAKE_CURRENT_SOURCE_DIR}/../lib/lib")
install(TARGETS ${PY_TARGET} DESTINATION "${INSTALL_PREFIX}")

# -----------------------------------------------------------------------------
# Tests
# -----------------------------------------------------------------------------
enable_testing()

set(TEST_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/test_splines.py")
if(WIN32)
  set(PY_PATH_SEP "\\;")
else()
  set(PY_PATH_SEP ":")
endif()
if(EXISTS "${TEST_SCRIPT}")
  add_test(
    NAME python_import_splines
    COMMAND "${Python_EXECUTABLE}" "${TEST_SCRIPT}" --module-dir "$<TARGET_FILE_DIR:${PY_TARGET}>"
  )

  set_tests_properties(python_import_splines PROPERTIES
    # ";" separates ctest ENVIRONMENT entries: join the path list with the
    # platform path separator instead.
    ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:${PY_TARGET}>${PY_PATH_SEP}${INSTALL_PREFIX}${PY_PATH_SEP}$ENV{PYTHONPATH}"
  )

  add_custom_target(tests
    COMMAND "${CMAKE_CTEST_COMMAND}" --output-on-failure
    DEPENDS ${PY_TARGET}
    WORKING_DIRECTORY "${CMAKE_BINARY_DIR}"
  )
endif()
