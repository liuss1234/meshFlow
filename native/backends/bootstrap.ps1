param([Parameter(Mandatory=$true)][string]$Directory,
      [Parameter(Mandatory=$true)][string]$Python)
$ErrorActionPreference='Stop'
# Windows x64 wheels locked to CPython 3.14, no system-site-packages or pip modifications.
if(Test-Path -LiteralPath $Directory){throw 'Choose a new environment directory'}
& $Python -c "import sys,platform;assert sys.version_info[:2]==(3,14) and sys.platform=='win32' and platform.machine()=='AMD64'"
if($LASTEXITCODE){throw 'Requires CPython 3.14 win_amd64'}
& $Python -m venv --without-pip $Directory
if($LASTEXITCODE){throw 'venv failed'}
$exe=(Resolve-Path (Join-Path $Directory 'Scripts/python.exe')).Path
& $Python -m pip --python $exe install --no-cache-dir --only-binary=:all: --report (Join-Path $Directory 'upstream.json') --require-hashes -r (Join-Path $PSScriptRoot 'windows314.lock')
if($LASTEXITCODE){throw 'Provider dependencies failed; do not use this environment'}
& $exe -I -B -c "import netgen,netgen.occ,netgen.meshing as ng;print(netgen.__version__);assert hasattr(ng.Mesh,'GenerateVolumeMesh') and hasattr(ng.Mesh,'OptimizeVolumeMesh')"
if($LASTEXITCODE){throw 'Netgen ABI failed'}
Write-Output "MESHFLOW_BACKEND_PYTHON=$exe"
