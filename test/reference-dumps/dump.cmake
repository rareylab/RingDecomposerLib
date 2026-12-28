# Compare the output of `Test_static dump` to the reference dumps in the
# directory of this script, or update them (see README).
#
# compare: cmake -DTEST_TOOL=<Test_static> -DINPUT=<file.dimacs>
#                -DOUTPUT_DIR=<dir> -P dump.cmake
# update:  cmake -DTEST_TOOL=<Test_static> -DUPDATE_FROM=<dir with .dimacs files>
#                -P dump.cmake

function(run_dump INPUT_FILE RESULT)
  execute_process(COMMAND "${TEST_TOOL}" dump "${INPUT_FILE}"
                  OUTPUT_VARIABLE output RESULT_VARIABLE status)
  if(NOT "${status}" STREQUAL "0")
    message(FATAL_ERROR "'${TEST_TOOL} dump ${INPUT_FILE}' failed: ${status}")
  endif()
  # line endings on Windows
  string(REPLACE "\r" "" output "${output}")
  set(${RESULT} "${output}" PARENT_SCOPE)
endfunction()

if(UPDATE_FROM)
  file(GLOB inputs "${UPDATE_FROM}/*.dimacs")
  foreach(input ${inputs})
    get_filename_component(name "${input}" NAME_WE)
    run_dump("${input}" dump)
    file(WRITE "${CMAKE_CURRENT_LIST_DIR}/${name}.dump" "${dump}")
  endforeach()
  return()
endif()

get_filename_component(name "${INPUT}" NAME_WE)
set(reference_file "${CMAKE_CURRENT_LIST_DIR}/${name}.dump")
set(output_file "${OUTPUT_DIR}/${name}.dump")

run_dump("${INPUT}" dump)
file(WRITE "${output_file}" "${dump}")

if(NOT EXISTS "${reference_file}")
  message(FATAL_ERROR "no reference dump '${reference_file}', "
          "create it with the target 'update_reference_dumps'")
endif()

file(READ "${reference_file}" reference)
# git may check out the file with Windows line endings
string(REPLACE "\r" "" reference "${reference}")

if(NOT "${dump}" STREQUAL "${reference}")
  # only to show the differences, the comparison above is the test
  find_program(DIFF diff)
  find_program(GIT git)
  if(DIFF)
    execute_process(COMMAND "${DIFF}" -u --strip-trailing-cr
                    "${reference_file}" "${output_file}")
  elseif(GIT)
    execute_process(COMMAND "${GIT}" --no-pager diff --no-index
                    --ignore-space-at-eol "${reference_file}" "${output_file}")
  endif()
  message(FATAL_ERROR "'${output_file}' differs from the reference "
          "'${reference_file}', see reference-dumps/README")
endif()
