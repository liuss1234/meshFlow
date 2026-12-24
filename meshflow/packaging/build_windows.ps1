param(
    [string]$Python = "python"
)

$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent $PSScriptRoot
Push-Location $Root
try {
    & $Python -m pip install -e ".[gui]" pyinstaller
    if ($LASTEXITCODE -ne 0) { throw "dependency installation failed" }
    & $Python -m PyInstaller --noconfirm --clean "$Root\packaging\meshflow.spec"
    if ($LASTEXITCODE -ne 0) { throw "PyInstaller build failed" }
    Write-Host "Built $Root\dist\MeshFlow\MeshFlow.exe"
}
finally {
    Pop-Location
}
