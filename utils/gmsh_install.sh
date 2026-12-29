#!/usr/bin/env bash

set -euo pipefail

# Installation directories
INSTALL_DIR="$HOME/software/usr/local"
BUILD_DIR="$(mktemp -d)"
JOBS="${JOBS:-8}"

trap 'rm -rf "$BUILD_DIR"' EXIT

# Handle root and non-root environments
SUDO=()

if (( EUID != 0 )); then
    SUDO=(sudo)
fi

# Install dependencies
"${SUDO[@]}" apt-get update

"${SUDO[@]}" apt-get install -y --no-install-recommends \
    build-essential \
    cmake \
    git \
    ca-certificates \
    python3 \
    libtbb-dev \
    libocct-foundation-dev \
    libocct-modeling-data-dev \
    libocct-modeling-algorithms-dev \
    libocct-data-exchange-dev \
    libocct-ocaf-dev \
    libocct-visualization-dev

# Download Gmsh
gmsh_ref_args=()
if [[ -n "${GMSH_REF:-}" ]]; then
    gmsh_ref_args=(--branch "$GMSH_REF")
fi
git clone --depth 1 "${gmsh_ref_args[@]}" \
    https://gitlab.onelab.info/gmsh/gmsh.git \
    "$BUILD_DIR/gmsh"

# Configure Gmsh
cmake -S "$BUILD_DIR/gmsh" -B "$BUILD_DIR/build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$INSTALL_DIR" \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_INSTALL_INCLUDEDIR=include \
    -DENABLE_BUILD_SHARED=ON \
    -DENABLE_BUILD_LIB=OFF \
    -DENABLE_BUILD_DYNAMIC=OFF \
    -DENABLE_PRIVATE_API=ON \
    -DENABLE_OCC=ON \
    -DENABLE_OCC_CAF=ON \
    -DENABLE_FLTK=OFF

# Verify OpenCASCADE configuration
if ! grep -Eq '^#define HAVE_OCC([[:space:]]|$)' \
    "$BUILD_DIR/build/src/common/GmshConfig.h"; then
    echo "Error: OpenCASCADE support is not enabled." >&2
    exit 1
fi

# Build and install Gmsh
cmake --build "$BUILD_DIR/build" --target shared --parallel "$JOBS"
cmake --install "$BUILD_DIR/build"

# Configure current environment
export GMSH_ROOT="$INSTALL_DIR"
export GMSH_INC="$GMSH_ROOT/include"
export GMSH_LIB="$GMSH_ROOT/lib"
export LD_LIBRARY_PATH="$GMSH_LIB${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export CMAKE_PREFIX_PATH="$GMSH_ROOT${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
export PYTHONPATH="$GMSH_LIB${PYTHONPATH:+:$PYTHONPATH}"

# Test Python API and OpenCASCADE
python3 - <<'PY'
import gmsh

gmsh.initialize()

try:
    gmsh.model.add("test")
    gmsh.model.occ.addPoint(0.0, 0.0, 0.0, 0.1)
    gmsh.model.occ.synchronize()

    print(f"Gmsh version: {gmsh.__version__}")
    print(f"Python module: {gmsh.__file__}")
    print("OpenCASCADE: OK")
finally:
    gmsh.finalize()
PY

# Persist environment variables
if ! grep -Fxq '# Gmsh environment' "$HOME/.bashrc" 2>/dev/null; then
    cat >> "$HOME/.bashrc" <<'EOF'

# Gmsh environment
export GMSH_ROOT="$HOME/software/usr/local"
export GMSH_INC="$GMSH_ROOT/include"
export GMSH_LIB="$GMSH_ROOT/lib"
export LD_LIBRARY_PATH="$GMSH_LIB${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export CMAKE_PREFIX_PATH="$GMSH_ROOT${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
export PYTHONPATH="$GMSH_LIB${PYTHONPATH:+:$PYTHONPATH}"
EOF
fi

# Update older environment configurations
if ! grep -Fq 'export PYTHONPATH="$GMSH_LIB' "$HOME/.bashrc"; then
    cat >> "$HOME/.bashrc" <<'EOF'
export PYTHONPATH="$GMSH_LIB${PYTHONPATH:+:$PYTHONPATH}"
EOF
fi

echo "Gmsh successfully installed in $INSTALL_DIR"
echo "Run: source ~/.bashrc"