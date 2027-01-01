#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "$0")/../../common.sh" bulk/admc

"$apps/bulk_admc.epm" -p electron -N 5000 -T 300 --doping 1e16 \
    --Ex 1000 -t 2e-12 --dt 1e-14 --seed 1234 --export-displacements -d out
