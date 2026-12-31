set(HEADER_FILES_LIBEPP
  SymmetryPoints.h
  bz_meshfile.hpp
  NonLocalParameters.hpp
  NonLocalFunctional.hpp
  SpinOrbitParameters.hpp
  SpinOrbitFunctional.hpp
  Options.h
  epm_material.hpp
  bessel_func.hpp
  Hamiltonian.h
  Vector3D.h
  Vector3D.inl
  BandStructure.h
  effective_mass.hpp
  epm_properties.hpp
  DielectricFunction.hpp
  Pseudopotential.h)

set(SOURCE_FILES_LIBEPP
  epm_material.cpp
  SymmetryPoints.cpp
  Options.cpp
  Hamiltonian.cpp
  NonLocalFunctional.cpp
  BandStructure.cpp
  effective_mass.cpp
  epm_properties.cpp
  Pseudopotential.cpp
  SpinOrbitFunctional.cpp
  DielectricFunction.cpp
  bz_meshfile.cpp)

add_library(libepp STATIC ${SOURCE_FILES_LIBEPP} ${HEADER_FILES_LIBEPP})

target_include_directories(libepp PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

# Link with reuired libraries
target_link_libraries(libepp PUBLIC uepm::common uepm::physics)
target_link_libraries(libepp PUBLIC Eigen3::Eigen yaml-cpp::yaml-cpp rapidcsv fmt::fmt)
target_link_libraries(libepp PUBLIC OpenMP::OpenMP_CXX)
target_include_directories(libepp PUBLIC ${GMSH_INC} ${rapidcsv_SOURCE_DIR})
target_link_libraries(libepp PUBLIC ${GMSH_LIB})

  target_link_libraries(libepp PUBLIC OpenMP::OpenMP_CXX)

# All users of this library will need at least C++20
target_compile_features(libepp PUBLIC cxx_std_20)
