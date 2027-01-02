#!/usr/bin/env bash
set -euo pipefail

# Run with bash from any directory. Requires Python with gmsh and NumPy.
# Pass a new run directory and optionally a full BZ mesh with at least two
# conduction and two valence bands and its neighboring k-star map. Otherwise
# the workflow generates both meshes.
# Set DEVICE_TRANSPORT=hbmc to use the hybrid runner.
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
project_dir=$(cd -- "$example_dir/../../../.." && pwd)
source "$example_dir/../../../apps.sh"
run_dir=${1:-"$project_dir/build/pn_reverse_fbmc"}
transport=${DEVICE_TRANSPORT:-fbmc}
case "$transport" in
  fbmc|hbmc) ;;
  *) echo "DEVICE_TRANSPORT must be fbmc or hbmc" >&2; exit 2 ;;
esac

if (( $# > 2 )); then
  echo "Usage: bash $0 [new-run-directory] [full-bz-mesh-with-bands.msh]" >&2
  exit 2
fi

bz_input=""
if [[ -n ${2:-} ]]; then
  bz_input=$(realpath -e -- "$2")
fi

python3 -c 'import gmsh, numpy'
mkdir -- "$run_dir"
cd -- "$run_dir"

bz_mesh=${bz_input:-bz_bands.msh}
# Keep reused meshes at their original path so the solver can find the k-star map.
UEPM_WORKFLOW_BZ_MESH="$bz_mesh" awk '
  /^  bz_mesh: / {
    path = ENVIRON["UEPM_WORKFLOW_BZ_MESH"]
    quote = sprintf("%c", 39)
    gsub(quote, quote quote, path)
    print "  bz_mesh: " quote path quote
    next
  }
  { print }
' "$example_dir/pn_reverse.yaml" > pn_reverse.yaml

python3 "$project_dir/python/PBMC/pn_generator.py" pn_2d.msh \
  --device-type pn --dimension 2 --length 0.25 --width 0.08 \
  --hmin 0.008 --hmax 0.015 --diffusion-length 0.065 \
  --n-level 1e17 --p-level 1e17 \
  --contact-doping-length 0.015 --contact-doping-level 1e17 --no-plot

bash "$example_dir/../../prepare_full_band.sh" "$bz_input"

"device_${transport}.epm" --config pn_reverse.yaml
