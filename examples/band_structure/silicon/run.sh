#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "$0")/../../common.sh" band_structure/silicon

"$apps/epm_bands.epm" -m Si -p LGX -b 8 -N 100 -n 10 -j "$threads" -r .
