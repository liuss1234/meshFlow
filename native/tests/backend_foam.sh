#!/usr/bin/env bash
# WSL/Linux: bash backend_foam.sh /path/to/backend_matrix /path/to/new/log/folder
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
# Input: fresh backend_matrix folder. Only emitted raw meshes, no modification.
printf 'profile,model,mode,exit,verdict\n' > "$out/results.csv"
checked=0
failed=0
shopt -s nullglob
for receipt in "$batch"/[A-F]/*/{poly,prism}/receipt.json; do
    sub=${receipt#"$batch/"};profile=${sub%%/*};sub=${sub#*/};model=${sub%%/*};sub=${sub#*/};mode=${sub%%/*}
    [[ $model =~ ^[0-9]+-[a-z0-9-]+$ ]] || exit 5
    src=${receipt%/*}/mesh/constant/polyMesh
    [[ -f "$src/boundary" ]] || continue
    path="$out/$profile-$model-$mode.log"
    cp -- "$src"/{points,faces,owner,neighbour,boundary} "$work/constant/polyMesh/"
    rc=0; checkMesh -case "$work" -constant -noFunctionObjects -nonOrthThreshold 65 > "$path" 2>&1 || rc=$?
    verdict=failed
    if [[ $rc == 0 ]] && grep -Eq '^[[:space:]]*Mesh OK\.[[:space:]]*$' "$path" &&
       grep -Eq '^End[[:space:]]*$' "$path" && ! grep -Eq 'Failed [0-9]+ mesh checks?|FOAM FATAL' "$path"; then
      verdict=ok
    else
      ((++failed))
    fi
    ((++checked))
    printf '%s,%s,%s,%d,%s\n' "$profile" "$model" "$mode" "$rc" "$verdict" | tee -a "$out/results.csv"
done
printf 'OpenFOAM %s: %d/%d passed\n' "$WM_PROJECT_VERSION" "$((checked-failed))" "$checked"
[[ $checked -gt 0 && $failed == 0 ]]
