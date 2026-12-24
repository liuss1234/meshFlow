# Exercise the same MainWindow/Workflow implementation as the product, in offscreen mode.
# Read-only inputs. Do not reuse a previous batch or the live GUI preferences.
param(
  [Parameter(Mandatory)][string]$Bin,
  [Parameter(Mandatory)][string]$Cases,
  [Parameter(Mandatory)][string]$Fan,
  [Parameter(Mandatory)][string]$Output,
  [Parameter(Mandatory)][string]$TempDir
)
$ErrorActionPreference='Stop'
$Bin=(Resolve-Path -LiteralPath $Bin).Path
$Cases=(Resolve-Path -LiteralPath $Cases).Path
$Fan=(Resolve-Path -LiteralPath $Fan).Path
if (Test-Path -LiteralPath $Output) { throw 'A fresh verification output is required' }
$exe=Join-Path $Bin 'gui_size_tests.exe'
$hints=Join-Path $Bin 'geometry-hints.json'
$demo=Join-Path $Bin 'examples/polyhedra/box.step'
$base=Join-Path $Fan 'blades.recipe.json'
$paths=@($exe,$hints,$demo,$base,"$Bin/meshflow_gui.exe","$Bin/meshflow.exe")
foreach($path in $paths){if(!(Test-Path -LiteralPath $path -PathType Leaf)){throw "Missing $path"}}
$env:QT_QPA_PLATFORM='offscreen'
$env:OMP_NUM_THREADS='1';$env:OPENBLAS_NUM_THREADS='1'
$env:TEMP=$TempDir; $env:TMP=$TempDir
[void][IO.Directory]::CreateDirectory($TempDir)
[void][IO.Directory]::CreateDirectory($Output)
Get-FileHash -LiteralPath $paths | ConvertTo-Json | Set-Content -Encoding UTF8 "$Output/files.json"
$empty="$Output/isolated"
[void][IO.Directory]::CreateDirectory("$empty/examples/polyhedra")
Copy-Item -LiteralPath $exe -Destination $empty
Copy-Item -LiteralPath $demo -Destination "$empty/examples/polyhedra"
$env:PATH="$Bin;"+$env:PATH
function Verify([string]$name, [string]$test, [string]$mode) {
  $folder=Join-Path $Output $name
  [void][IO.Directory]::CreateDirectory($folder)
  $params=@($Cases,$Fan,$folder)
  if($mode){$params+=$mode}
  $log=Join-Path $folder 'test.log'
  & $test @params *> $log
  $exit=$LASTEXITCODE
  Get-Content -LiteralPath $log -Tail 3
  if ($exit -ne 0) { throw "Failed: $name, see $log" }
}
Verify 'window' $exe '--window'
Verify 'disabled' $exe '--disable-hints'
Verify 'missing' "$empty/gui_size_tests.exe" '--without-hints'
Verify 'profiles' $exe ''
$wins=Import-Csv -LiteralPath "$Output/window/window.csv"
$profiles=Import-Csv -LiteralPath "$Output/profiles/profiles.csv"
if($wins.Count -ne 17 -or $profiles.Count -ne 17 -or ($wins.model | Sort-Object -Unique).Count -ne 17){throw 'Incomplete window matrix'}
foreach($w in $wins){
  $match=@($profiles | Where-Object model -eq $w.model)
  if ($match.Count -ne 1 -or $w.passed -ne '1' -or $match[0].closed -ne '1' -or
     $w.solid -ne $match[0].solid -or $w.global -ne $match[0].standard -or $w.min -ne $match[0].min_standard) {throw "Profile mismatch: $($w.model)"}
}
Write-Output 'PASS: window and profile sizes, solids and closed surfaces agree in all 17 rows'
