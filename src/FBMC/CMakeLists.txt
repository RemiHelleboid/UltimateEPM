set(HEADER_FILES_LIBFBMC
single_part_fbmc.hpp
bulk_fbmc_simulation.hpp
particle.hpp
fbmc_transport_kernel.hpp
device_fbmc_simulation.hpp
fbmc_device_runner.hpp
fbmc_device_poisson.hpp

  )


set(SOURCE_FILES_LIBFBMC
  single_part_fbmc.cpp
  particle.cpp
  fbmc_transport_kernel.cpp
  device_fbmc_simulation.cpp
  fbmc_device_config.cpp
  fbmc_device_runner.cpp
  fbmc_device_poisson.cpp
)

add_library(lib_fbmc STATIC ${SOURCE_FILES_LIBFBMC} ${HEADER_FILES_LIBFBMC})
add_library(uepm::fbmc ALIAS lib_fbmc)

target_include_directories(lib_fbmc PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

# Link with reuired libraries
target_link_libraries(lib_fbmc PUBLIC libepp lib_bzmesh uepm::mesh libfile PRIVATE libpoisson)
target_link_libraries(lib_fbmc PUBLIC Eigen3::Eigen rapidcsv fmt::fmt)


target_link_libraries(lib_fbmc PUBLIC OpenMP::OpenMP_CXX)

# All users of this library will need at least C++20
target_compile_features(lib_fbmc PUBLIC cxx_std_20)
target_link_libraries(lib_fbmc PUBLIC uepm::device_io)
