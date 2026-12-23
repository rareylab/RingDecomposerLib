cmake_minimum_required (VERSION 3.5...3.28)
project (RingDecomposerLib VERSION 1.1.3)

enable_testing()

option(BUILD_SHARED_LIBS "Build RingDecomposerLib as a shared library" OFF)

# external options -- build example
option(BUILD_MINIMAL_EXAMPLE "Build minimal example" OFF)

# external options -- build our RDKit testing tool
option(BUILD_RDKIT_BENCHMARK "Build the Benchmark with RDKit" OFF)

# external options -- register memory-intensive tests (several GB RAM)
option(BUILD_LARGE_TESTS "Register large stress tests (ctest -L large)" OFF)

# external options -- build python wrapper
option(BUILD_PYTHON_WRAPPER "Build python wrapper" OFF)

# external options -- python executable
set(PYTHON_EXECUTABLE "" CACHE STRING "Python executable for building of the extension")

if(PYTHON_EXECUTABLE STREQUAL "")
  find_program(PYTHON "python")
else()
  set(PYTHON "${PYTHON_EXECUTABLE}")
endif()

# external options -- python flags
set(PYTHON_FLAGS "" CACHE STRING "Python flags")

# external options -- rdkit include directories
set(RDKIT_INCLUDE_DIR "" CACHE STRING "Rdkit include dir")

# external options -- rdkit include directories
set(RDKIT_LIB_DIR "" CACHE STRING "Rdkit library dir")

set(SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src")
set(LIB_SOURCE_DIR "${SOURCE_DIR}/RingDecomposerLib")
set(PYTHON_SOURCE_DIR "${SOURCE_DIR}/python")

set(PYTHON_TEST "${PYTHON_SOURCE_DIR}/test/test.py")
set(TEST_DIR "${CMAKE_CURRENT_SOURCE_DIR}/test")

set(CMAKE_INSTALL_RPATH "\$ORIGIN/lib")

include_directories(${LIB_SOURCE_DIR})
add_subdirectory("${LIB_SOURCE_DIR}")
add_subdirectory("${SOURCE_DIR}/Test")

if(BUILD_MINIMAL_EXAMPLE)
  add_subdirectory("${SOURCE_DIR}/MinimalExample")
endif()

if(BUILD_RDKIT_BENCHMARK)
  add_subdirectory("${SOURCE_DIR}/RDKitBenchmark")
endif()

if(BUILD_PYTHON_WRAPPER)
  add_subdirectory("${PYTHON_SOURCE_DIR}")
endif()

add_subdirectory("${TEST_DIR}")

target_include_directories(RingDecomposerLib PUBLIC $<INSTALL_INTERFACE:$<INSTALL_PREFIX>/include>)

include(CMakePackageConfigHelpers)
write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/RingDecomposerLibConfigVersion.cmake"
  VERSION 1.1.3
  COMPATIBILITY AnyNewerVersion
)

configure_package_config_file(
  "config.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/RingDecomposerLibConfig.cmake"
  INSTALL_DESTINATION "lib/cmake/RingDecomposerLib"
)

install(
  FILES
  "${CMAKE_CURRENT_BINARY_DIR}/RingDecomposerLibConfigVersion.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/RingDecomposerLibConfig.cmake"
  DESTINATION "lib/cmake/RingDecomposerLib"
)

export(
  EXPORT RingDecomposerLibTargets
  FILE "${CMAKE_CURRENT_BINARY_DIR}/RingDecomposerLibTargets.cmake"
)

install(
  EXPORT RingDecomposerLibTargets
  FILE "RingDecomposerLibTargets.cmake"
  DESTINATION "lib/cmake/RingDecomposerLib"
)
