#!/usr/bin/env bash
set -euo pipefail
case_name=${1:-0V}
case "$case_name" in
    0V|1V|1V_relaxed|dynamic) ;;
    *) echo "Usage: $0 [0V|1V|1V_relaxed|dynamic] [--full]" >&2; exit 2 ;;
esac
duration=(--set simulation.final_time_s=1e-15)
if [[ $# == 2 && ${2:-} == --full ]]; then
    duration=()
elif (( $# > 1 )); then
    echo 'Expected --full for a full simulation.' >&2
    exit 2
fi
source "$(dirname -- "$0")/../../../common.sh" device_simulation/nmos/pbmc
name="nMOS_Vg_$case_name"
if (( ${#duration[@]} )); then name="${name}_short"; fi
"$apps/device_pbmc.epm" -c "$examples/device_simulation/nmos/pbmc/config_nmos_Vg_$case_name.yaml" \
    "${duration[@]}" --set run.output_directory="$out/$name"
