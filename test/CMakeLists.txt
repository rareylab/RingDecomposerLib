file(GLOB files "${TEST_DIR}/*.dimacs")
foreach(filename ${files})
    get_filename_component(tname "${filename}" NAME_WE)
    add_test(NAME "test_${tname}" WORKING_DIRECTORY "${TEST_DIR}"
             COMMAND "${STATIC_TEST}" "validate" "${filename}" "200")
endforeach()

# compare the exact calculation results to the references
# (see reference-dumps/README)
set(DUMP_SCRIPT "${TEST_DIR}/reference-dumps/dump.cmake")
foreach(filename ${files})
    get_filename_component(tname "${filename}" NAME_WE)
    add_test(NAME "dump_${tname}"
             COMMAND "${CMAKE_COMMAND}" "-DTEST_TOOL=$<TARGET_FILE:${STATIC_TEST}>"
             "-DINPUT=${filename}" "-DOUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/dumps"
             -P "${DUMP_SCRIPT}")
endforeach()

# overwrite the references with the current results
add_custom_target(update_reference_dumps
    COMMAND "${CMAKE_COMMAND}" "-DTEST_TOOL=$<TARGET_FILE:${STATIC_TEST}>"
            "-DUPDATE_FROM=${TEST_DIR}" -P "${DUMP_SCRIPT}"
    DEPENDS "${STATIC_TEST}" VERBATIM)

if(BUILD_MINIMAL_EXAMPLE)
    add_test(NAME "test_minimal_static" WORKING_DIRECTORY "${TEST_DIR}"
            COMMAND "${STATIC_MINIMALEXAMPLE}")
endif()

if (PYTHON AND BUILD_PYTHON_WRAPPER)
    foreach(filename ${files})
        get_filename_component(tname "${filename}" NAME_WE)
        add_test(NAME "python_test_${tname}" WORKING_DIRECTORY "${TEST_DIR}"
	             COMMAND "${PYTHON}" "${PYTHON_TEST}" "--input" "${filename}")
    endforeach()
endif()

# K_20 has C(20, 3) = 1,140 cycle prototypes of weight 3 (each one an URF),
# more than 64 odd cycle families in one BCC
add_test(NAME "test_complete_graph_20" COMMAND TestCompleteGraph 20)

# prototype limit: K_20 has exactly C(20, 3) = 1,140 cycle prototypes,
# K_75 must be rejected before the URF relation matrix is allocated
add_test(NAME "test_limit_complete_graph_20" COMMAND TestCompleteGraph 20 1140)
add_test(NAME "test_limit_complete_graph_20_exceeded" COMMAND TestCompleteGraph 20 1139)
add_test(NAME "test_limit_complete_graph_75_exceeded" COMMAND TestCompleteGraph 75 65535)

# K_74 has 64,824 and K_75 has 67,525 cycle prototypes of weight 3,
# just below and above 2^16.
if(BUILD_LARGE_TESTS)
  foreach(n 74 75)
    add_test(NAME "test_complete_graph_${n}" COMMAND TestCompleteGraph "${n}")
    set_tests_properties("test_complete_graph_${n}" PROPERTIES LABELS large)
  endforeach()
endif()
