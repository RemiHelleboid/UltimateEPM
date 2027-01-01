# Shared by the quick examples. Keep generated data outside the source tree.
set -euo pipefail
examples=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
root=$(dirname -- "$examples")
apps=$(cd -- "${UEPM_APPS_DIR:-$root/build/apps}" && pwd) || {
    echo 'Build the applications first or set UEPM_APPS_DIR.' >&2
    exit 1
}
threads=${NTHREADS:-4}
out="$root/build/examples/$1"
mkdir -p "$out"
cd "$out"
echo "Output directory: $out"
