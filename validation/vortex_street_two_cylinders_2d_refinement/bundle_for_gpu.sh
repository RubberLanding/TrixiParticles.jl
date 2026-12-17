#!/bin/bash
# Create a self-contained tarball (TrixiParticles + PointNeighbors ef/tree-gpu + run env)
# for transferring to a remote GPU machine via scp/rsync.
#
# Usage:
#   ./validation/vortex_street_two_cylinders_2d_refinement/bundle_for_gpu.sh [output.tar.gz]
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$SCRIPT_DIR/../.." && pwd)
PN_REPO=$(cd "$REPO/../PointNeighbors-tree-gpu" && pwd)
OUT_TAR=${1:-"$REPO/e4_two_cylinders_gpu_bundle.tar.gz"}

STAGING=$(mktemp -d)
trap 'rm -rf "$STAGING"' EXIT

mkdir -p "$STAGING/bundle/TrixiParticles.jl" "$STAGING/bundle/PointNeighbors-tree-gpu"

git -C "$REPO" archive HEAD | tar -x -C "$STAGING/bundle/TrixiParticles.jl"
git -C "$PN_REPO" archive HEAD | tar -x -C "$STAGING/bundle/PointNeighbors-tree-gpu"

mkdir -p "$STAGING/bundle/TrixiParticles.jl/run"
cp "$REPO/run/Project.toml" "$STAGING/bundle/TrixiParticles.jl/run/Project.toml"
sed 's|"/mnt/ssd/home/nschum25/refinement/PointNeighbors-tree-gpu"|"../../PointNeighbors-tree-gpu"|g' \
    "$REPO/run/Project.toml" > "$STAGING/bundle/TrixiParticles.jl/run/Project.toml"

tar -czf "$OUT_TAR" -C "$STAGING" bundle
echo "Created bundle: $OUT_TAR"
echo "On the remote GPU machine:"
echo "  tar -xzf $(basename "$OUT_TAR")"
echo "  cd bundle/TrixiParticles.jl"
echo "  julia --project=run -e 'using Pkg; Pkg.add(\"CUDA\"); Pkg.instantiate()'"

