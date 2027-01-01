#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "$0")/../../common.sh" bulk/pbmc

"$apps/bulk_pbmc.epm" -m Si -p electron --runner self-scattering \
    -N 5000 -T 300 --Ex 1000 -t 2e-12 -e 0.6 -j "$threads" -d out
