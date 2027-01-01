find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
execute_process(COMMAND "${Python3_EXECUTABLE}" -c "import yaml"
                RESULT_VARIABLE yaml_status)
if(NOT yaml_status EQUAL 0)
  message(FATAL_ERROR "Install PyYAML for ${Python3_EXECUTABLE} to run benchmarks")
endif()

find_program(HYPERFINE_EXECUTABLE NAMES hyperfine)
if(NOT HYPERFINE_EXECUTABLE)
  include(Hyperfine.cmake)
endif()
execute_process(COMMAND "${HYPERFINE_EXECUTABLE}" --version
                RESULT_VARIABLE status OUTPUT_VARIABLE version OUTPUT_STRIP_TRAILING_WHITESPACE)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "Cannot run ${HYPERFINE_EXECUTABLE}. Set HYPERFINE_EXECUTABLE to a working host binary.")
endif()
message(STATUS "Application benchmarks: ${version} (${HYPERFINE_EXECUTABLE})")
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/hyperfine-path.txt" "${HYPERFINE_EXECUTABLE}\n")

set(epm_apps epm_bands.epm)
set(bz_apps bz_mesh.epm bz_bands.epm bz_dos.epm)
set(bulk_apps bulk_admc.epm bulk_pbmc.epm bulk_fbmc.epm bz_mesh.epm bz_bands.epm scattering_elph_fbmc.epm)
set(device_apps device_pbmc.epm)

function(benchmark_target name suite)
  add_custom_target(${name}
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/run.py"
            --build-dir "${PROJECT_BINARY_DIR}" --apps-dir "$<TARGET_FILE_DIR:epm_bands.epm>"
            --suite "${suite}" --profile quick
    DEPENDS ${ARGN}
    USES_TERMINAL VERBATIM)
endfunction()

benchmark_target(benchmark all ${epm_apps} ${bz_apps} ${bulk_apps} ${device_apps})
foreach(suite epm bz bulk device)
  benchmark_target(benchmark_${suite} ${suite} ${${suite}_apps})
endforeach()
