param([Parameter(Mandatory=$true)][string]$Kit,[Parameter(Mandatory=$true)][string]$Batch,
      [Parameter(Mandatory=$true)][string]$Exe,[Parameter(Mandatory=$true)][string]$Build,
      [string]$Python='python',[string]$Previous='provider01',[int]$Jobs=2)
$ErrorActionPreference='Stop'
if($Batch -notmatch '^[A-Za-z0-9_-]+$' -or $Previous -notmatch '^[A-Za-z0-9_-]+$'){throw 'Use an ASCII run tag'}
if($env:PYTHONOPTIMIZE){throw 'Python audit requires assertions'}
$here=$PSScriptRoot; $out="$Kit/runs/$Batch"; $prev="$Kit/runs/$Previous";$frozen="$Kit/engines/$Batch";$engine="$frozen/meshflow.exe"
if((Test-Path -LiteralPath $out) -or (Test-Path -LiteralPath $frozen)){throw 'Choose a fresh batch name'}
if((Get-FileHash -LiteralPath $Exe).Hash -ne (Get-FileHash -LiteralPath "$Build/meshflow.exe").Hash){throw 'CLI and CTest build differ'}
ctest --test-dir $Build -j 1 --output-on-failure
if($LASTEXITCODE){throw 'CTest'}
New-Item -Type Directory -Path "$frozen/backends" | Out-Null
Copy-Item -LiteralPath $Exe -Destination $engine
$libs=@('gmsh.dll','libgmsh.dll') | ForEach-Object { Join-Path (Split-Path $Exe) $_ } | Where-Object {Test-Path -LiteralPath $_}
if (@($libs).Count -ne 1){throw 'Place exactly one matching Gmsh DLL next to the tested executable'}
$lib=Get-Item -LiteralPath $libs
Copy-Item -LiteralPath $lib.FullName -Destination $frozen
Copy-Item -LiteralPath "$here/../backends/worker.py","$here/../backends/poly_dual.sh" -Destination "$frozen/backends"
$env:MESHFLOW_BACKEND_WORKER="$frozen/backends/worker.py";$env:OMP_NUM_THREADS='1';$env:OPENBLAS_NUM_THREADS='1'
Get-FileHash $engine,(Join-Path $frozen $lib.Name),$env:MESHFLOW_BACKEND_WORKER,"$frozen/backends/poly_dual.sh" | ConvertTo-Json |Set-Content "$frozen/frozen.json"
function Audit([string]$Script, [string[]]$Params){
    & $Python -B -X utf8 "$here/$Script.py" @Params
    if($LASTEXITCODE){throw "Audit failed: $Script. Retain receipts, no fallback."}
}
& $Python -B -X utf8 "$here/regress_step.py" $Kit $Batch --exe $engine --compare $Previous --jobs $Jobs --foam14 FanOF14
$gate=$LASTEXITCODE
if(!(Test-Path "$out/foam14/results.csv")){throw 'Missing OF14 or incomplete run'}
Audit fv_regression @($out,"$out/fv",'--exports')
Audit mesh_hotspots @($out,"$out/hotspots",'--logs',"$out/foam14")
Audit joint_zones @($out,"$out/hotspots",$out)
foreach($base in (@($Previous,'jointcaps')|Select-Object -Unique)){
    $prev="$Kit/runs/$base"; $to="$out/against-$base"
    $oldhot="$prev/hotspots"
    if(!(Test-Path "$oldhot/summary.csv")){$oldhot="$to/hotspots";Audit mesh_hotspots @($prev,$oldhot,'--logs',"$prev/foam14")}
    Audit joint_zones @($prev,$oldhot,"$to/old")
    Audit compare_caps @($prev,$out,"$to/cap-size.csv")
    Audit cap_tail @('step',$prev,$out,$to)
    Audit fv_columns @($prev,$out,$to)
    Audit audit_joint_disks @($prev,$out,$oldhot,"$out/hotspots",$to)
    Copy-Item -LiteralPath "$out/extreme.csv" -Destination $to
    Audit track_extremes @($prev,$out,"$to/old",$to)
}
if($gate){throw 'Regression gate failed; do not release'}
