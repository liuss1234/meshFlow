param([Parameter(Mandatory=$true)][string]$Build,[int]$Jobs=3)
$ErrorActionPreference='Stop'
if(Test-Path -LiteralPath $Build){throw 'Use a new build directory; do not overwrite the frozen benchmark'}
$env:Path='C:\msys64\ucrt64\bin;'+$env:Path
$native=(Resolve-Path "$PSScriptRoot/..").Path
cmake -S $native -B $Build -G Ninja '-DCMAKE_CXX_FLAGS=-O2' '-DMESHFLOW_BUILD_GUI=ON'
if($LASTEXITCODE){throw 'configure failed'}
cmake --build $Build -j $Jobs
if($LASTEXITCODE){throw 'build failed'}
ctest --test-dir $Build --output-on-failure -j 1
if($LASTEXITCODE){throw 'CTest failed'}
