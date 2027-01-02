# Shared by the quick examples. Keep generated data outside the source tree.
set -euo pipefail
examples=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
root=$(dirname -- "$examples")
source "$examples/apps.sh"
threads=${NTHREADS:-4}
out="$root/build/examples/$1"
mkdir -p "$out"
cd "$out"
echo "Output directory: $out"
