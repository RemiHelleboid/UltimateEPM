#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "$0")/../common.sh" dielectric_function

"$apps/epm_dielectric.epm" -c "$examples/dielectric_function/si.epsilon.yaml" \
    --mode optical --Nkx 4 --Nky 4 --Nkz 4 --estep 0.1 -o Si
