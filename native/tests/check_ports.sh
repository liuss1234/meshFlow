#!/usr/bin/env bash
# bash check_ports.sh <job-with-QFlux> <new-evidence-dir>
[[ ( $# == 2 || ( $# == 3 && $3 == --off ) ) && -d $1/QFlux ]] || exit 2
first=matched; expected=12
if [[ ${3:-} == --off ]]; then first=generated; expected=16; fi
phase=$(realpath "$1"); out=$(realpath -m "$2")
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
for key in "$first" assembled; do
  for model in inlet outlet stator rotor; do
    report=quality_checks.json
    if [[ $key == generated ]]; then
      zone=$phase/run/$model
      if [[ $model == rotor ]]; then zone=$phase/blades; fi
      report=product_checks.json
    elif [[ $key == matched ]]; then
      [[ $model == rotor || $model == stator ]] || continue
      zone=$phase/QFlux/matched/$model
    else
      zone=$phase/QFlux/$model
    fi
    src="$zone/constant/polyMesh"
    cp -- "$src"/{points,faces,owner,neighbour,boundary} "$work/constant/polyMesh/"
    (cd "$work/constant/polyMesh"; sha256sum points faces owner neighbour boundary) > "$out/$key-$model.sha256"
    if [[ -f $src/meshflowLayers ]]; then (cd "$src"; sha256sum meshflowLayers) >> "$out/$key-$model.sha256"; fi
    sha256sum "$zone/$report" > "$out/$key-$model.quality.sha256"
    for lim in 65 80; do
      path="$out/$key-$model-$lim.log"
    rc=0; checkMesh -case "$work" -constant -noFunctionObjects -nonOrthThreshold "$lim" > "$path" 2>&1 || rc=$?
    sha256sum "$path" > "$path.sha256"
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
printf 'OF14 pre-assembly and assembled 65/80: %d/%d OK\n' "$((checked-failed))" "$checked"
[[ $checked == "$expected" && $failed == 0 ]]
