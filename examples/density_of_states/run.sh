#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "$0")/../common.sh" density_of_states
source "$examples/mesh.sh"
"$apps/bz_dos.epm" -f bz_bands.msh -m Si -c 2 -v 4 \
    --bz-domain full -e 200 -j "$threads"
