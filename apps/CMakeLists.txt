# Create the main executables
add_executable(epm_bands.epm epm_bands.cpp)
target_link_libraries(epm_bands.epm PRIVATE libepp)
target_compile_features(epm_bands.epm PRIVATE cxx_std_20)

add_executable(epm_properties.epm epm_properties.cpp)
target_link_libraries(epm_properties.epm PRIVATE libepp fmt::fmt)
target_compile_features(epm_properties.epm PRIVATE cxx_std_20)

add_executable(bz_bands.epm bz_bands.cpp)
target_link_libraries(bz_bands.epm PRIVATE libepp lib_bzmesh uepm::PBMC Eigen3::Eigen)
target_compile_features(bz_bands.epm PRIVATE cxx_std_20)

add_executable(bz_dos.epm bz_dos.cpp)
target_link_libraries(bz_dos.epm PRIVATE libepp lib_bzmesh)
target_compile_features(bz_dos.epm PRIVATE cxx_std_20)

add_executable(epm_eigenstates.epm epm_eigenstates.cpp)
target_link_libraries(epm_eigenstates.epm PRIVATE libepp lib_bzmesh)
target_compile_features(epm_eigenstates.epm PRIVATE cxx_std_20)

add_executable(scattering_elph_fbmc.epm scattering_elph_fbmc.cpp)
target_link_libraries(scattering_elph_fbmc.epm PRIVATE libepp lib_bzmesh fmt::fmt)
target_compile_features(scattering_elph_fbmc.epm PRIVATE cxx_std_20)

add_executable(bulk_fbmc.epm bulk_fbmc.cpp)
target_link_libraries(bulk_fbmc.epm PRIVATE libepp lib_bzmesh lib_fbmc)
target_compile_features(bulk_fbmc.epm PRIVATE cxx_std_20)

add_executable(device_fbmc.epm device_fbmc.cpp)
target_link_libraries(device_fbmc.epm PRIVATE lib_fbmc libfile)
target_compile_features(device_fbmc.epm PRIVATE cxx_std_20)

add_executable(bulk_pbmc.epm bulk_pbmc.cpp)
target_link_libraries(bulk_pbmc.epm PRIVATE libepp lib_PBMC)
target_compile_features(bulk_pbmc.epm PRIVATE cxx_std_20)

add_executable(scattering_elph_pbmc.epm scattering_elph_pbmc.cpp)
target_link_libraries(scattering_elph_pbmc.epm PRIVATE uepm::PBMC fmt::fmt)
target_compile_features(scattering_elph_pbmc.epm PRIVATE cxx_std_20)

add_executable(device_pbmc.epm device_pbmc.cpp)
target_link_libraries(device_pbmc.epm PRIVATE libepp uepm::PBMC uepm::mesh libfile)
target_compile_features(device_pbmc.epm PRIVATE cxx_std_20)

add_executable(device_admc.epm device_admc.cpp)
target_link_libraries(device_admc.epm PRIVATE uepm::ADMC fmt::fmt)
target_compile_features(device_admc.epm PRIVATE cxx_std_20)

add_executable(bulk_admc.epm bulk_admc.cpp)
target_link_libraries(bulk_admc.epm PRIVATE uepm::ADMC fmt::fmt)
target_compile_features(bulk_admc.epm PRIVATE cxx_std_20)

add_executable(device_mmmc.epm device_mmmc.cpp)
target_link_libraries(device_mmmc.epm PRIVATE uepm::MMMC fmt::fmt)
target_compile_features(device_mmmc.epm PRIVATE cxx_std_20)

add_executable(device_hbmc.epm device_hbmc.cpp)
target_link_libraries(device_hbmc.epm PRIVATE uepm::HBMC)

add_executable(scattering_impact.epm scattering_impact.cpp)
target_link_libraries(scattering_impact.epm PRIVATE libepp lib_bzmesh)
target_compile_features(scattering_impact.epm PRIVATE cxx_std_20)

add_executable(bz_mesh.epm bz_mesh.cpp)
target_link_libraries(bz_mesh.epm PRIVATE libepp lib_bzmesh)
target_compile_features(bz_mesh.epm PRIVATE cxx_std_20)
target_include_directories(bz_mesh.epm PRIVATE ${GMSH_INC})
target_link_libraries(bz_mesh.epm PRIVATE ${GMSH_LIB})

if(ENABLE_MPI_BUILD)
  add_executable(epm_dielectric.epm epm_dielectric.cpp)
  target_link_libraries(epm_dielectric.epm PRIVATE libepp lib_bzmesh)
  target_compile_features(epm_dielectric.epm PRIVATE cxx_std_20)
  target_link_libraries(epm_dielectric.epm PRIVATE MPI::MPI_CXX)
endif(ENABLE_MPI_BUILD)
