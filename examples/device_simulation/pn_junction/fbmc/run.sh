#!/usr/bin/env bash
set -euo pipefail

# Run with bash from any directory. Requires Python with gmsh and NumPy.
# Pass a new run directory and optionally a full BZ mesh with at least two
# conduction and two valence bands and its neighboring k-star map. Otherwise
# the workflow generates both meshes.
# Set DEVICE_TRANSPORT=hbmc to use the hybrid runner.
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
project_dir=$(cd -- "$example_dir/../../../.." && pwd)
apps_dir=$(cd -- "${UEPM_APPS_DIR:-$project_dir/build/apps}" && pwd)
run_dir=${1:-"$project_dir/build/pn_reverse_fbmc"}
threads=${NTHREADS:-8}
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

if [[ -z "$bz_input" ]]; then
  "$apps_dir/bz_mesh.epm" --mode conduction --level 0 --mesh 0.1 \
    --bz-domain full --nogui -o bz_geometry.msh
  "$apps_dir/bz_bands.epm" -f bz_geometry.msh -m Si -c 2 -v 2 -n 10 \
    --bz-domain full -j "$threads" -w -o bz_bands.msh
fi

for carrier in electron hole; do
  if [[ "$carrier" == electron ]]; then
    bands=(-c 2 -v 0)
  else
    bands=(-c 0 -v 2)
  fi
  "$apps_dir/scattering_elph_fbmc.epm" -f "$bz_mesh" -m Si --carrier "$carrier" \
    "${bands[@]}" --phonon-params fischetti --bz-domain full \
    -T 300 -E 0.5 -j "$threads" -w --rates-only --skip-mesh-vtk \
    --export-rates --rates-out "${carrier}_rates.csv"
done

"$apps_dir/device_${transport}.epm" --config pn_reverse.yaml
