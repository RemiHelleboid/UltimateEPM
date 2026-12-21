# Create the main executables
add_executable(EmpiricalPseudoPotentialMain EmpiricalPseudoPotentialMain.cpp)
target_link_libraries(EmpiricalPseudoPotentialMain PRIVATE libepp)
target_compile_features(EmpiricalPseudoPotentialMain PRIVATE cxx_std_20)

add_executable(epm_valley_fit epm_valley_fit.cpp)
target_link_libraries(epm_valley_fit PRIVATE libepp fmt::fmt)
target_compile_features(epm_valley_fit PRIVATE cxx_std_20)

add_executable(epm_band_edges epm_band_edges.cpp)
target_link_libraries(epm_band_edges PRIVATE libepp fmt::fmt)
target_compile_features(epm_band_edges PRIVATE cxx_std_20)

add_executable(BandsOnBZ BandsOnBZ.cpp)
target_link_libraries(BandsOnBZ PRIVATE libepp lib_bzmesh uepm::PBMC Eigen3::Eigen)
target_compile_features(BandsOnBZ PRIVATE cxx_std_20)

add_executable(DOS_MeshBZ DOS_MeshBZ.cpp)
target_link_libraries(DOS_MeshBZ PRIVATE libepp lib_bzmesh)
target_compile_features(DOS_MeshBZ PRIVATE cxx_std_20)

add_executable(fullstates.epm fullstates.cpp)
target_link_libraries(fullstates.epm PRIVATE libepp lib_bzmesh)
target_compile_features(fullstates.epm PRIVATE cxx_std_20)

add_executable(elph.epm elph.cpp)
target_link_libraries(elph.epm PRIVATE libepp lib_bzmesh fmt::fmt)
target_compile_features(elph.epm PRIVATE cxx_std_20)

add_executable(fbmc.epm fbmc.cpp)
target_link_libraries(fbmc.epm PRIVATE libepp lib_bzmesh lib_fbmc)
target_compile_features(fbmc.epm PRIVATE cxx_std_20)

add_executable(device_fbmc.epm fbmc_device.cpp)
target_link_libraries(device_fbmc.epm PRIVATE lib_fbmc libfile)
target_compile_features(device_fbmc.epm PRIVATE cxx_std_20)

add_executable(pbmc.epm pbmc_bulk.cpp)
target_link_libraries(pbmc.epm PRIVATE libepp lib_PBMC)
target_compile_features(pbmc.epm PRIVATE cxx_std_20)

add_executable(pbmc_rates pbmc_rates.cpp)
target_link_libraries(pbmc_rates PRIVATE uepm::PBMC fmt::fmt)
target_compile_features(pbmc_rates PRIVATE cxx_std_20)

add_executable(device_pbmc.epm pbmc_device.cpp)
target_link_libraries(device_pbmc.epm PRIVATE libepp uepm::PBMC uepm::mesh libfile)
target_compile_features(device_pbmc.epm PRIVATE cxx_std_20)

add_executable(device_admc.epm admc_device.cpp)
target_link_libraries(device_admc.epm PRIVATE uepm::ADMC fmt::fmt)
target_compile_features(device_admc.epm PRIVATE cxx_std_20)

add_executable(admc_bulk.epm admc_bulk.cpp)
target_link_libraries(admc_bulk.epm PRIVATE uepm::ADMC fmt::fmt)
target_compile_features(admc_bulk.epm PRIVATE cxx_std_20)

add_executable(device_mmmc.epm mmmc_device.cpp)
target_link_libraries(device_mmmc.epm PRIVATE uepm::MMMC fmt::fmt)
target_compile_features(device_mmmc.epm PRIVATE cxx_std_20)

add_executable(device_hbmc.epm hbmc_device.cpp)
target_link_libraries(device_hbmc.epm PRIVATE uepm::HBMC)

add_executable(impact_io.epm impact_io.cpp)
target_link_libraries(impact_io.epm PRIVATE libepp lib_bzmesh)
target_compile_features(impact_io.epm PRIVATE cxx_std_20)

add_executable(bz_meshing.epm bz_meshing.cpp)
target_link_libraries(bz_meshing.epm PRIVATE libepp lib_bzmesh)
target_compile_features(bz_meshing.epm PRIVATE cxx_std_20)
target_include_directories(bz_meshing.epm PRIVATE ${GMSH_INC})
target_link_libraries(bz_meshing.epm PRIVATE ${GMSH_LIB})

if(ENABLE_MPI_BUILD)
  add_executable(epsilon.epm epsilon.cpp)
  target_link_libraries(epsilon.epm PRIVATE libepp lib_bzmesh)
  target_compile_features(epsilon.epm PRIVATE cxx_std_20)
  target_link_libraries(epsilon.epm PRIVATE MPI::MPI_CXX)
endif(ENABLE_MPI_BUILD)
