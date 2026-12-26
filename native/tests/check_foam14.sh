#!/usr/bin/env bash
# WSL/Linux: bash check_foam14.sh /path/to/kit/runs/batch /path/to/new/log/folder
# No sorting, renumbering, or fixing the supplied files. Never run the case's own dictionaries.
[[ $# == 2 && -d "$1" && -f "$1/engine.json" ]] || exit 2
batch=$(realpath "$1") || exit 2
out=$(realpath -m "$2") || exit 2
mkdir -- "$out" || exit 2
source /opt/openfoam14/etc/bashrc >/dev/null || exit 2
set -euo pipefail
export LC_ALL=C
[[ $WM_PROJECT_VERSION == 14 ]] || exit 2
command -v checkMesh
work=$(mktemp -d /tmp/meshflow-of14-XXXXXXXX)
[[ $work == /tmp/meshflow-of14-???????? && $(realpath "$work") == "$work" ]] || exit 3
cleanup() {
# Only our disposable regular copies: no removals in the input tree and no recursive operations.
for file in "$work/constant/polyMesh/"{points,faces,owner,neighbour,boundary} "$work/system/"{controlDict,fvSchemes,fvSolution}; do
  if [[ -f "$file" && ! -L "$file" ]]; then unlink "$file"; fi
done
rmdir "$work/constant/polyMesh" "$work/constant" "$work/system" "$work" 2>/dev/null || printf 'Remaining scratch data: %s\n' "$work"
}
trap cleanup EXIT
mkdir -p "$out" "$work/system" "$work/constant/polyMesh"
cat > "$work/system/controlDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application checkMesh;
startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; runTimeModifiable false;
EOF
cat > "$work/system/fvSchemes" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; }
divSchemes { default none; } laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; } snGradSchemes { default corrected; }
EOF
cat > "$work/system/fvSolution" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers {}
EOF
printf 'model,mode,exit,verdict\n' > "$out/results.csv"
checked=0
failed=0
missing=0
for id in {01..13}; do
  models=("$batch"/"$id"-*)
  [[ ${#models[@]} == 1 && -d ${models[0]} ]] || exit 5
  model=$(basename "${models[0]}")
  [[ $model =~ ^[0-9][0-9]-[a-z0-9-]+$ ]] || exit 5
  for mode in poly prism; do
    src=${models[0]}/$mode/mesh/constant/polyMesh
    path=$out/$model-$mode.log
    if ! cp -- "$src"/{points,faces,owner,neighbour,boundary} "$work/constant/polyMesh/" 2>"$path"; then
      # Never run checkMesh on stale files after a missing or partial generation.
      ((++missing))
      printf '%s,%s,2,missing\n' "$model" "$mode" | tee -a "$out/results.csv"
      continue
    fi
    (cd "$work/constant/polyMesh"; sha256sum points faces owner neighbour boundary) > "$path.mesh.sha256"
    if [[ -f $src/meshflowLayers ]]; then (cd "$src"; sha256sum meshflowLayers) >> "$path.mesh.sha256"; fi
    rc=0; checkMesh -case "$work" -constant -noFunctionObjects -nonOrthThreshold 65 > "$path" 2>&1 || rc=$?
    sha256sum "$path" > "$path.sha256"
    verdict=failed
    if [[ $rc == 0 ]] && grep -Eq '^[[:space:]]*Mesh OK\.[[:space:]]*$' "$path" &&
       grep -Eq '^End[[:space:]]*$' "$path" && ! grep -Eq 'Failed [0-9]+ mesh checks?|FOAM FATAL' "$path"; then
      verdict=ok
    else
      ((++failed))
    fi
    ((++checked))
    printf '%s,%s,%d,%s\n' "$model" "$mode" "$rc" "$verdict" | tee -a "$out/results.csv"
  done
done
printf 'OpenFOAM %s: %d/%d passed; %d missing\n' "$WM_PROJECT_VERSION" "$((checked-failed))" "$checked" "$missing"
[[ $checked == 26 && $failed == 0 ]]
