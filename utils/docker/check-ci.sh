#!/usr/bin/env bash
# Run inside the CI image with the checkout as the working directory.
set -euo pipefail

build_dir="${1:-build}"
"${CXX:-c++}" --version
cmake --version
python3 -c "import gmsh; print('Gmsh', gmsh.__version__)"
cmake -S . -B "$build_dir" -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DENABLE_MARCH_NATIVE=OFF -DENABLE_MPI_BUILD=ON \
    -DENABLE_BUILD_TEST=ON -DBUILD_TESTING=ON
grep -qx 'ENABLE_MPI_BUILD:BOOL=ON' "$build_dir/CMakeCache.txt" || {
    echo 'MPI was requested but CMake disabled it.' >&2
    exit 1
}
cmake --build "$build_dir" --parallel "${JOBS:-4}"
ctest --test-dir "$build_dir" --output-on-failure --no-tests=error
