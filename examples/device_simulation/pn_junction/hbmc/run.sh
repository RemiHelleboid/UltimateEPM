#!/usr/bin/env bash
set -euo pipefail

# Usage: bash run.sh [new-run-directory] [full-bz-mesh-with-bands.msh]
project_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../../.." && pwd)
if (( $# == 0 )); then
  set -- "$project_dir/build/pn_reverse_hbmc"
fi

DEVICE_TRANSPORT=hbmc exec bash "$project_dir/examples/device_simulation/pn_junction/fbmc/run.sh" "$@"
