# Building UltimateEPM

The commands below use Bash on Debian or Ubuntu.
For a standalone image with all applications compiled, see the [Docker setup](../utils/docker/README.md).

1. [Clone the repository](#clone-the-repository).
2. [Install Gmsh](#install-gmsh) if needed.
3. [Create `build/` and compile the band structure application](#build-ultimateepm).
4. [Run the silicon example](#silicon-example) to verify the build.
5. [Build the remaining applications](#all-applications) as needed.
6. [Run the test suite](#running-tests) (optional).

## Clone the repository

Install Git if needed.

```bash
sudo apt-get update
sudo apt-get install git ca-certificates
```

```bash
git clone https://github.com/RemiHelleboid/UltimateEPM.git
cd UltimateEPM
```

## Install Gmsh

Skip this step if a compatible `gmsh.h` and `libgmsh.so` are already installed. For other installation paths, see [Gmsh paths](#gmsh-paths).

The [installer](../utils/gmsh_install.sh) builds Gmsh with OpenCASCADE and Python support, without the GUI. Run it from `UltimateEPM/` as a regular user. It uses `sudo` for system packages.

```bash
bash utils/gmsh_install.sh
source ~/.bashrc
```

The script installs Gmsh under `~/software/usr/local`, updates `~/.bashrc` and checks the Python API. A successful check prints `OpenCASCADE: OK`.

The default is 8 build jobs. Use `JOBS=2 bash utils/gmsh_install.sh` to reduce memory use.

Alternatively, install the distribution package if it provides a recent enough version of Gmsh.

```bash
sudo apt-get install build-essential cmake libgmsh-dev
```

## Build UltimateEPM

From `UltimateEPM/`, build the band structure application. The first CMake run downloads dependencies from GitHub and GitLab.

```bash
mkdir build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
cmake --build . --target epm_bands.epm --parallel 4
```

### Silicon example

Run from `build/`.

```bash
./apps/epm_bands.epm \
  -m Si -p LGX -b 8 -N 100 -n 10 -j 4 -r si
head -n 6 si/EPM_Si_nb_bands_8_path_LGX_size_basis_137.txt
```

The header should contain `Si`, `NBands 8` and `Path LGX`. The default model gives a gap of about 1.06 eV along L → Γ → X.

### All applications

```bash
cmake --build . --parallel 4
```

Executables are in `./apps/`. Use `--target` to build [specific applications](../README.md#applications), such as the two ADMC solvers.

```bash
cmake --build . --target bulk_admc.epm device_admc.epm --parallel 4
./apps/bulk_admc.epm --help
```

`--parallel` controls compilation. Simulation threads are set with `-j` or in the device YAML file.

## Dependencies

UltimateEPM requires CMake 3.15 or later, C and C++ compilers, C++20 support, OpenMP and Gmsh. Clang requires the matching OpenMP development package.

[CMake](../CMakeLists.txt) downloads Eigen, yaml-cpp, fmt and rapidcsv. Tests also require doctest, which CMake downloads automatically. The repository includes TCLAP and fast-cpp-csv-parser.

### Optional packages

```bash
# MPI compiler support and launcher for epm_dielectric.epm
sudo apt-get install libopenmpi-dev openmpi-bin

# Numerical libraries detected automatically when available
sudo apt-get install libblas-dev liblapack-dev

# API documentation and static analysis
sudo apt-get install doxygen graphviz clang-tidy
```

## Gmsh paths

Check the paths selected by CMake from `build/`.

```bash
grep -E '^GMSH_(INCLUDE_DIR|LIBRARY):' CMakeCache.txt
```

To switch versions, return to `UltimateEPM/` with `cd ..` and use a separate build directory. Set `GMSH_DIR` to the directory containing `include/` and `lib/` or `lib64/`. The [Gmsh finder](../cmake/FindGmsh.cmake) checks `GMSH_INC` and `GMSH_LIB` first.

```bash
unset GMSH_INC GMSH_LIB  # Clear any hints from the installer
export GMSH_DIR="$HOME/opt/gmsh"
mkdir build-gmsh
cd build-gmsh
cmake .. -DCMAKE_BUILD_TYPE=Release
grep -E '^GMSH_(INCLUDE_DIR|LIBRARY):' CMakeCache.txt
```

If the paths are correct, run `cmake --build . --parallel 4`. Otherwise, set both paths explicitly. Replace `lib` with `lib64` where applicable.

```bash
cmake .. \
  -DGMSH_INCLUDE_DIR="$GMSH_DIR/include" \
  -DGMSH_LIBRARY="$GMSH_DIR/lib/libgmsh.so"
cmake --build . --parallel 4
```

If `libgmsh.so` is missing at runtime, add its directory to the library search path.

```bash
export LD_LIBRARY_PATH="$GMSH_DIR/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
```

## Build options

Run `cmake .. -DNAME=VALUE` from `build/`, then rebuild. List cached settings with `cmake -LAH -N .`. Use a new build directory when changing compilers or generators.

| Option | Default | Description |
| --- | --- | --- |
| `CMAKE_BUILD_TYPE` | `RelWithDebInfo` in a Git clone, otherwise `Release` | Build type, e.g. `Debug` or `Release`. |
| `ENABLE_MPI_BUILD` | `ON` | Builds `epm_dielectric.epm` when MPI for C++ is available. |
| `ENABLE_MARCH_NATIVE` | `ON` | Optimizes Release and RelWithDebInfo builds for the local CPU. |
| `ENABLE_IPO` | `OFF` | Enables interprocedural optimization (LTO) for Release builds only. CMake checks C++ compiler and linker support. Linking may take longer and use more memory. |
| `ENABLE_FAST_MATH` | `OFF` | Enables optimizations that may change floating-point results. |
| `ENABLE_BUILD_TEST` | `OFF` | Builds tests. Requires `BUILD_TESTING=ON`. |
| `ENABLE_BENCHMARKS` | `OFF` | Adds [application benchmarks](../benchmarks/README.md). Requires Python 3.9+ and PyYAML. CPM fetches Hyperfine if needed. |
| `ENABLE_BUILD_DOC` | `OFF` | Generates API documentation with Doxygen. |
| `ENABLE_CLANG_TIDY` | `OFF` | Runs clang-tidy during compilation if available. |
| `IGNORE_CONDA_PREFIX` | `ON` | Excludes the active Conda prefix from CMake searches. |
| `UEPM_MATERIAL_DATA_DIR` | [data/materials](../data/materials/) | Absolute path to an existing material directory. |

### Cluster build

Load the compiler and library modules, then run from `UltimateEPM/`. This example uses OpenMP without MPI or CPU-specific optimizations.

```bash
mkdir build-cluster
cd build-cluster
cmake .. -DCMAKE_BUILD_TYPE=Release \
  -DENABLE_MARCH_NATIVE=OFF -DENABLE_MPI_BUILD=OFF
cmake --build . --parallel 4
```

Compute nodes need access to the material files and shared libraries. For `epm_dielectric.epm`, set `-DENABLE_MPI_BUILD=ON` and check for `MPI found`.

## Running tests

From `UltimateEPM/`, create a separate test build using the [CI](../.github/workflows/ci.yaml) build type.

```bash
mkdir build-tests
cd build-tests
cmake .. -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DENABLE_BUILD_TEST=ON -DBUILD_TESTING=ON
cmake --build . --parallel 4
ctest --output-on-failure
```

List [test labels](../tests/CMakeLists.txt) and run the ADMC tests. Labels are case-sensitive.

```bash
ctest --print-labels
ctest -L '^ADMC$' --output-on-failure
```

## Troubleshooting

| Problem | Solution |
| --- | --- |
| Gmsh not found | Check the [Gmsh paths](#gmsh-paths). |
| Missing `removeDuplicateElements` | [Update Gmsh](#install-gmsh). Use matching headers and library. |
| Missing `OpenMP_CXX` | Install the OpenMP headers and runtime for the selected compiler. |
| Download failure | Check GitHub and GitLab access, proxy settings and CA certificates. Rerun `cmake ..`. |
| `cc1plus` killed | Reduce memory use with `cmake --build . --parallel 1`. |
| Missing `epm_dielectric.epm` target | Install MPI development packages and rerun `cmake .. -DENABLE_MPI_BUILD=ON`. |
| No tests found | Enable [both test flags](#running-tests), build and run CTest in the same directory. |
| Missing material files after moving the repository | Rebuild in a new directory with the updated `UEPM_MATERIAL_DATA_DIR`. |

For detailed compiler output, run `cmake --build . --verbose --parallel 1`. Build reports should include the first error, compiler and CMake versions, and the configuration command.

[Back to the README](../README.md)
