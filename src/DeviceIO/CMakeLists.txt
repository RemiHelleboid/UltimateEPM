add_library(device_io STATIC device_config.cpp device_defaults.cpp device_cli.cpp device_output.cpp device_history.cpp device_particles.cpp device_visualization.cpp device_trajectories.cpp)
add_library(uepm::device_io ALIAS device_io)
target_include_directories(device_io PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(device_io PUBLIC yaml-cpp::yaml-cpp PRIVATE fmt::fmt libfile libmesh libphysics)
target_compile_features(device_io PUBLIC cxx_std_20)
target_compile_definitions(device_io PRIVATE UEPM_VERSION="${PROJECT_VERSION}")

# Record the build identity, including on machines without a Git checkout.
find_package(Git QUIET)
if(Git_FOUND AND EXISTS "${PROJECT_SOURCE_DIR}/.git")
  execute_process(COMMAND "${GIT_EXECUTABLE}" rev-parse HEAD
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}" OUTPUT_VARIABLE device_revision
    OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  execute_process(COMMAND "${GIT_EXECUTABLE}" status --porcelain --untracked-files=normal
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}" OUTPUT_VARIABLE device_changes
    RESULT_VARIABLE device_git_status ERROR_QUIET)
  if(device_revision AND device_git_status EQUAL 0)
    if(device_changes)
      set(device_dirty 1)
    else()
      set(device_dirty 0)
    endif()
    target_compile_definitions(device_io PRIVATE UEPM_REVISION="${device_revision}"
      UEPM_DIRTY=${device_dirty})
  endif()
endif()
target_compile_definitions(device_io PRIVATE
  UEPM_BUILD_TYPE="$<CONFIG>"
  UEPM_COMPILER="${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}"
  UEPM_IPO=$<AND:$<CONFIG:Release>,$<BOOL:${ENABLE_IPO}>>
  UEPM_FAST_MATH=$<BOOL:${ENABLE_FAST_MATH}>)
