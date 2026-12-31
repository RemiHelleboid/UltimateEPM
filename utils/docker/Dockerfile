FROM ubuntu:latest AS base

RUN apt-get update \
    && apt-get install -y --no-install-recommends git ca-certificates \
    && rm -rf /var/lib/apt/lists/*

FROM base AS source
ARG UEPM_REF=dev-main
RUN git clone --depth 1 --branch "$UEPM_REF" \
    https://github.com/RemiHelleboid/UltimateEPM.git /UltimateEPM

FROM base AS runtime
ARG JOBS=4

# Cache the Gmsh build independently of changes to the application sources.
COPY --from=source /UltimateEPM/utils/gmsh_install.sh /tmp/gmsh_install.sh
RUN DEBIAN_FRONTEND=noninteractive HOME=/opt JOBS="$JOBS" bash /tmp/gmsh_install.sh \
    && rm -f /tmp/gmsh_install.sh /opt/.bashrc \
    && rm -rf /var/lib/apt/lists/*

ENV GMSH_ROOT=/opt/software/usr/local
ENV GMSH_INC=${GMSH_ROOT}/include \
    GMSH_LIB=${GMSH_ROOT}/lib \
    CMAKE_PREFIX_PATH=${GMSH_ROOT} \
    LD_LIBRARY_PATH=${GMSH_ROOT}/lib \
    PYTHONPATH=${GMSH_ROOT}/lib

RUN apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        libopenmpi-dev openmpi-bin libblas-dev liblapack-dev \
        clang-tidy doxygen graphviz \
        python3-numpy python3-scipy python3-matplotlib python3-pandas python3-yaml \
    && rm -rf /var/lib/apt/lists/*

COPY --from=source --chown=ubuntu:ubuntu /UltimateEPM /opt/UltimateEPM
RUN mkdir /opt/UltimateEPM/build && chown ubuntu:ubuntu /opt/UltimateEPM/build
USER ubuntu
WORKDIR /opt/UltimateEPM
# Older UEPM_REF revisions still build the band application under its original name.
RUN python3 -c "import gmsh, numpy, scipy, matplotlib, pandas, yaml" \
    && cd build \
    && cmake .. -DCMAKE_BUILD_TYPE=Release -DENABLE_MARCH_NATIVE=OFF \
        -DENABLE_MPI_BUILD=ON -DENABLE_BUILD_TEST=ON -DBUILD_TESTING=ON \
    && cmake --build . --parallel "$JOBS" \
    && if [ ! -x ./apps/epm_bands.epm ]; then ln -s EmpiricalPseudoPotentialMain ./apps/epm_bands.epm; fi \
    && ./apps/epm_bands.epm -m Si -p LGX -b 8 -N 100 -n 10 -j 1 -r /tmp/si \
    && grep -q '^# NBands 8$' /tmp/si/EPM_Si_nb_bands_8_path_LGX_size_basis_137.txt \
    && rm -rf /tmp/si

WORKDIR /opt/UltimateEPM/build
CMD ["bash"]
