cmake_minimum_required(VERSION 3.15)

# Use a silicon parameter set whose sampled minimum differs from the standalone
# valley default. A hardcoded 0.85 center would give a different fit.
function(run_properties name)
  set(output "${CMAKE_CURRENT_BINARY_DIR}/epm_properties_${name}.csv")
  execute_process(
    COMMAND "${APP}" -m Si -d local-remi-2026 -o "${output}" ${ARGN}
    RESULT_VARIABLE status)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "epm_properties failed for ${name}")
  endif()
  file(STRINGS "${output}" rows)
  list(POP_FRONT rows header)
  if(NOT header STREQUAL "quantity,value")
    message(FATAL_ERROR "Unexpected CSV header in ${output}")
  endif()
  set(${name} "${rows}" PARENT_SCOPE)
endfunction()

run_properties(edges --mode edges)
string(REGEX MATCH "delta_cbm_kx_reduced,([^;]+)" match "${edges}")
set(center "${CMAKE_MATCH_1}")
if(NOT center OR center STREQUAL "0.85")
  message(FATAL_ERROR "Expected a distinct Delta minimum, got '${center}'")
endif()
run_properties(valley --mode valley --k0 "${center},0,0")
run_properties(combined)
if(NOT "k0_x_reduced,${center}" IN_LIST valley OR NOT valley MATCHES "non_parabolicity_eV_inv,")
  message(FATAL_ERROR "Missing valley fit at the requested center")
endif()
if(NOT combined STREQUAL "${edges};${valley}")
  message(FATAL_ERROR "Combined properties differ from the separate calculations")
endif()
