#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "$0")/../../common.sh" bulk/fbmc

mesh_size=0.1
source "$examples/mesh.sh"
"$apps/scattering_elph_fbmc.epm" -f bz_bands.msh -m Si --carrier electron \
    --phonon-params fischetti --bz-domain full -c 2 -v 0 -T 300 -E 0.5 \
    -j "$threads" -w --rates-only --skip-mesh-vtk --export-rates --rates-out rates.csv
"$apps/bulk_fbmc.epm" -f bz_bands.msh -p rates.csv -m Si --carrier electron \
    --phonon-params fischetti --bz-domain full -c 2 -v 0 -N 5000 -j "$threads" \
    -T 300 -e 0.5 -t 2e-12 --warmup 0.2 --Ex 1000 --seed 1234 \
    --disable-impact-ionization --skip-mesh-vtk -d out
