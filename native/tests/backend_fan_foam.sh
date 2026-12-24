#!/usr/bin/env bash
# WSL/Linux: bash backend_foam.sh /path/to/backend_matrix /path/to/new/log/folder
# No sorting, renumbering, or fixing the supplied files. Never run the case's own dictionaries.
# WSL/Linux: bash backend_fan_foam.sh baselineRoot phaseRoot newLogDirectory
[[ $# == 3 && -d $1 && -d $2 ]] || exit 2
old=$(realpath "$1"); phase=$(realpath "$2"); out=$(realpath -m "$3")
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
printf 'profile,zone,degrees,exit,verdict\n' > "$out/results.csv"
checked=0;failed=0
for key in default C B; do
  for model in inlet outlet stator blades; do
    mode=poly; [[ $model != blades ]] || mode=prism
    if [[ $key == default ]]; then
      zone=$old/run/$model; [[ $model != blades ]] || zone=$old/blades
    elif [[ $key == C ]]; then
      zone=$phase/fan-C/C/8025-$model/$mode/mesh
    else
      [[ $model == stator ]] || continue
      zone=$phase/stator-B/B/8025-stator/poly/mesh
    fi
    src="$zone/constant/polyMesh"
    cp -- "$src"/{points,faces,owner,neighbour,boundary} "$work/constant/polyMesh/"
    for lim in 65 80; do
      path="$out/$key-$model-$lim.log"
    rc=0; checkMesh -case "$work" -constant -noFunctionObjects -nonOrthThreshold "$lim" > "$path" 2>&1 || rc=$?
    verdict=failed
    if [[ $rc == 0 ]] && grep -Eq '^[[:space:]]*Mesh OK\.[[:space:]]*$' "$path" &&
       grep -Eq '^End[[:space:]]*$' "$path" && ! grep -Eq 'Failed [0-9]+ mesh checks?|FOAM FATAL' "$path"; then
      verdict=ok
    else
      ((++failed))
    fi
    ((++checked))
    printf '%s,%s,%d,%d,%s\n' "$key" "$model" "$lim" "$rc" "$verdict" | tee -a "$out/results.csv"
    done
  done
done
printf 'OF14 raw 65/80: %d/%d OK\n' "$((checked-failed))" "$checked"
[[ $checked == 18 && $failed == 0 ]]
