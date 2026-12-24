#!/usr/bin/env bash
# File-only bridge; no OpenFOAM headers or linked GPL objects in MeshFlow.
set -e
cd -- "$1"
source /opt/openfoam14/etc/bashrc >/dev/null
set -euo pipefail
export LC_ALL=C
[[ $WM_PROJECT_VERSION == 14 ]]
mkdir -p system
cat > system/controlDict <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application polyDualMesh;
startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17; writeCompression off;
EOF
cat > system/fvSchemes <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; }
divSchemes { default none; } laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; } snGradSchemes { default corrected; }
EOF
cat > system/fvSolution <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers {}
EOF
{ echo "$WM_PROJECT_VERSION"; sha256sum "$(command -v polyDualMesh)" "$(command -v checkMesh)" | cut -d' ' -f1; } > identity.txt
polyDualMesh -noFunctionObjects 60
checkMesh -constant -noFunctionObjects -nonOrthThreshold 65 > check.log 2>&1
