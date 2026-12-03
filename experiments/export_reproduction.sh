#!/bin/bash
# Export the reproduction repository (`PLAN.md` section 5, item 10) from a commit of this
# branch: a fresh git repository with one commit, holding only the files that the experiment
# runs need. The frozen thesis runs run from such an export (`REPRODUCIBILITY.md` rule 4), so
# the code that ran and the published code are the same.
#
#   experiments/export_reproduction.sh <commit> <output folder>
#
# Contents (explicit list, `PATHS` below): the TrixiParticles package code of <commit>, the
# drivers of the exported experiments with the shared code, the run environment (`run/` of
# this worktree, with the PointNeighbors path changed to the copy) and a copy of
# PointNeighbors at `PN_COMMIT`. Left out: plans, logs, reports, results, `dev/`,
# `transition/`, `AGENTS.md`, the tests, the docs and the development history.
#
# The run environment is not in git (`run/` is ignored). The export records the sha256 of its
# Manifest.toml; every run also stores its environment (`environments/<hash>/` of the results).
set -euo pipefail

if [ $# -ne 2 ]; then
    echo "usage: $0 <commit> <output folder>" >&2
    exit 1
fi

REPO=$(git rev-parse --show-toplevel)
COMMIT=$(git -C "$REPO" rev-parse --verify "$1^{commit}")
OUT=$2
PN_REPO=${PN_REPO:-$(cd "$REPO/../PointNeighbors.jl" && pwd)}
PN_COMMIT=4842a89b03c111286dd098322254cc72891f3725
RUN_ENV=$REPO/run

# Experiments of the export: E1 and E2 (frozen commit F1). E3 is added for F2.
PATHS=(
    Project.toml LICENSE.md AUTHORS.md CITATION.bib
    src ext examples
    experiments/common
    experiments/e1_tgv/run.jl experiments/e1_tgv/postprocess.jl
    experiments/e1_tgv/tgv_quantities.jl
    experiments/e2_pipe_flow/run.jl experiments/e2_pipe_flow/postprocess.jl
    experiments/e2_pipe_flow/poiseuille.jl experiments/e2_pipe_flow/plot_bounds.py
)

if [ -e "$OUT" ]; then
    echo "error: $OUT exists" >&2
    exit 1
fi
for f in Project.toml Manifest.toml; do
    if [ ! -f "$RUN_ENV/$f" ]; then
        echo "error: $RUN_ENV/$f missing" >&2
        exit 1
    fi
done
# The environment must develop this worktree and the sibling PointNeighbors checkout
grep -q 'PointNeighbors = {path = "../../PointNeighbors.jl"}' "$RUN_ENV/Project.toml"
grep -q 'TrixiParticles = {path = ".."}' "$RUN_ENV/Project.toml"

mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)

git -C "$REPO" archive "$COMMIT" -- "${PATHS[@]}" | tar -x -C "$OUT"

mkdir "$OUT/PointNeighbors.jl"
git -C "$PN_REPO" archive "$PN_COMMIT" | tar -x -C "$OUT/PointNeighbors.jl"

mkdir "$OUT/run"
sed 's|"../../PointNeighbors.jl"|"../PointNeighbors.jl"|' "$RUN_ENV/Project.toml" \
    > "$OUT/run/Project.toml"
sed 's|^path = "../../PointNeighbors.jl"$|path = "../PointNeighbors.jl"|' \
    "$RUN_ENV/Manifest.toml" > "$OUT/run/Manifest.toml"
grep -q '^path = "../PointNeighbors.jl"$' "$OUT/run/Manifest.toml"

# The project hash of the Manifest covers the PointNeighbors path: update it, and check that
# nothing else of the environment changes
cp "$OUT/run/Manifest.toml" "$OUT/run/Manifest.toml.orig"
julia --project="$OUT/run" -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
if ! diff <(grep -v '^project_hash = ' "$OUT/run/Manifest.toml.orig") \
          <(grep -v '^project_hash = ' "$OUT/run/Manifest.toml"); then
    echo "error: Pkg.resolve changed the environment" >&2
    exit 1
fi
rm "$OUT/run/Manifest.toml.orig"

MANIFEST_SHA=$(sha256sum "$RUN_ENV/Manifest.toml" | cut -d' ' -f1)
JULIA_VERSION=$(sed -n 's/^julia_version = "\(.*\)"$/\1/p' "$RUN_ENV/Manifest.toml")

cat > "$OUT/.gitignore" <<'EOF'
experiments/*/results/
Manifest.toml
!run/Manifest.toml
*.vtu
*.pvd
out*
EOF

cat > "$OUT/EXPORT.toml" <<EOF
# Where this export comes from
trixiparticles_commit = "$COMMIT"
trixiparticles_branch = "refinement/experiments"
pointneighbors_commit = "$PN_COMMIT"
pointneighbors_branch = "ef/tree-parallel"
run_manifest_sha256 = "$MANIFEST_SHA"
julia_version = "$JULIA_VERSION"
paths = [$(printf '"%s", ' "${PATHS[@]}" | sed 's/, $//')]
EOF

cat > "$OUT/README.md" <<EOF
# Reproduction: adaptive particle refinement in TrixiParticles.jl

The code behind the experiments E1 (Taylor-Green vortex) and E2 (plane Poiseuille flow) of
the thesis on adaptive particle refinement: TrixiParticles.jl with the refinement
(\`src/refinement/\`), PointNeighbors.jl (\`PointNeighbors.jl/\`), the experiment drivers
(\`experiments/\`) and the Julia environment they ran in (\`run/\`). \`EXPORT.toml\` names the
commits this export was made from.

## Setup

Julia $JULIA_VERSION. From this folder:

    julia --project=run -e 'using Pkg; Pkg.instantiate()'

## Runs

    julia --project=run -t 4 experiments/e1_tgv/run.jl --full
    julia --project=run -t 4 experiments/e2_pipe_flow/run.jl --full

\`--only=<pattern>\` runs the runs whose name contains the pattern, so a sweep can be split
into several processes. \`--profile=check\` runs one short case per experiment, to compare
with the published numbers. Each run writes \`experiments/<experiment>/results/<profile>/<run>/\`
(metrics, summary, run record) and a line in \`results/<profile>/INDEX.csv\`.

## Figures

    julia --project=run experiments/e1_tgv/postprocess.jl --full
    julia --project=run experiments/e2_pipe_flow/postprocess.jl --full
    julia --project=run experiments/e2_pipe_flow/postprocess.jl --full --case=box

The figure data goes to \`THESIS_FIGURE_DATA\` (default \`../thesis/figures/data\`).

## License

TrixiParticles.jl and PointNeighbors.jl are MIT licensed (\`LICENSE.md\`,
\`PointNeighbors.jl/LICENSE.md\`).
EOF

NAME=$(git -C "$REPO" config user.name)
EMAIL=$(git -C "$REPO" config user.email)
git -C "$OUT" init -q -b main
git -C "$OUT" add -A
git -C "$OUT" -c user.name="$NAME" -c user.email="$EMAIL" commit -q \
    -m "Export of refinement/experiments ${COMMIT:0:10}" \
    -m "TrixiParticles.jl: $COMMIT (refinement/experiments)
PointNeighbors.jl: $PN_COMMIT (ef/tree-parallel)
Run environment: Manifest.toml sha256 $MANIFEST_SHA, Julia $JULIA_VERSION"

echo "exported ${COMMIT:0:10} to $OUT as $(git -C "$OUT" rev-parse --short HEAD)"
