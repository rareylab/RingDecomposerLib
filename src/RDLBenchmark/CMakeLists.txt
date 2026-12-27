if(BUILD_BENCHMARK)
  # CMake config package of Boost (>= 1.70), not the FindBoost module
  find_package(Boost 1.70 CONFIG COMPONENTS program_options REQUIRED)
  function(build_benchmark BENCHMARK_EXECUTABLE LIBRARY)
    add_executable("${BENCHMARK_EXECUTABLE}" main.cpp)
    set_property(TARGET "${BENCHMARK_EXECUTABLE}" PROPERTY CXX_STANDARD 17)
    set_property(TARGET "${BENCHMARK_EXECUTABLE}" PROPERTY CXX_STANDARD_REQUIRED ON)
    target_link_libraries("${BENCHMARK_EXECUTABLE}" Boost::program_options "${LIBRARY}")
    install(TARGETS "${BENCHMARK_EXECUTABLE}" RUNTIME DESTINATION bin)
  endfunction()

  build_benchmark("RDLBenchmark" "${SHARED_LIBRARY}")
  build_benchmark("RDLBenchmark_static" "${STATIC_LIBRARY}")
endif()
