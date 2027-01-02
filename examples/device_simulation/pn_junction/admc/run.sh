#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "$0")/../../../common.sh" device_simulation/pn_junction/admc

device_admc.epm -c "$examples/device_simulation/pn_junction/pbmc/pn_reverse.yaml" \
    --set simulation.final_time_s=1e-15 --set transport.impact_ionization=false -o "$out/results"
