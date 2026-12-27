cmake_minimum_required (VERSION 3.5...3.28)
project (RingDecomposerLib VERSION 1.1.3)

enable_testing()

# external options -- build example
option(BUILD_MINIMAL_EXAMPLE "Build minimal example" OFF)

# external options -- build our benchmark tool
option(BUILD_BENCHMARK "Build the benchmark" OFF)

# deprecated name of BUILD_BENCHMARK
if(DEFINED BUILD_RDKIT_BENCHMARK)
  message(DEPRECATION "BUILD_RDKIT_BENCHMARK is deprecated, use BUILD_BENCHMARK instead")
  if(BUILD_RDKIT_BENCHMARK)
    set(BUILD_BENCHMARK ON)
  endif()
endif()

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

set(SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src")
set(LIB_SOURCE_DIR "${SOURCE_DIR}/RingDecomposerLib")
set(PYTHON_SOURCE_DIR "${SOURCE_DIR}/python")

set(SHARED_LIBRARY "RingDecomposerLib")
set(STATIC_LIBRARY "RingDecomposerLibStatic")

set(SHARED_TEST "Test")
set(STATIC_TEST "Test_static")

set(SHARED_MINIMALEXAMPLE "MinimalExample")
set(STATIC_MINIMALEXAMPLE "MinimalExample_static")

set(PYTHON_TEST "${PYTHON_SOURCE_DIR}/test/test.py")
set(TEST_DIR "${CMAKE_CURRENT_SOURCE_DIR}/test")

SET(CMAKE_INSTALL_RPATH "\$ORIGIN/lib")

include_directories(${LIB_SOURCE_DIR})
add_subdirectory("${LIB_SOURCE_DIR}")
add_subdirectory("${SOURCE_DIR}/Test")

if(BUILD_MINIMAL_EXAMPLE)
  add_subdirectory("${SOURCE_DIR}/MinimalExample")
endif()

if(BUILD_BENCHMARK)
  add_subdirectory("${SOURCE_DIR}/RDLBenchmark")
endif()

if(BUILD_PYTHON_WRAPPER)
  add_subdirectory("${PYTHON_SOURCE_DIR}")
endif()

add_subdirectory("${TEST_DIR}")
