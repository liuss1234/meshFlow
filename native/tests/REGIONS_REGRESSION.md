# Multi-region preview and post-R9 engineering checks

Run from `native/`. Keep the release and the experiments on separate branches and
in separate, **new** batch directories. On this Windows host create all outputs
under the appropriate directories of `D:\MeshFlow\`; set `TEMP`, `TMP` and
`TMPDIR` for the process. A WSL `checkMesh` invocation is local, not a solve.
Use the same `meshflow.exe`, `gmsh.dll`, provider scripts and hashed input
recipes within a batch. Preserve timeouts and warnings. Do not substitute a
successful diagnostic run for a failed gate.

## Region workflow

* Use **多区域网格** for multiple fluid bodies. The editor opens before generation.
  The selected subset retains the original `solid_id` values; excluding a neighbour
  reclassifies the contact as a wall, not a dangling interface. Excluded contacts
  are not silently added to the prism selection. The editor permits explicit
  isolation; the programmatic shortcut does not. Rotating interfaces require an
  axis and origin. A motion label does not solve or prescribe rotational speed.
* CLI: `meshflow plan-regions model.step NEW_DIRECTORY mm`. Inspect
  `contact-candidates.json` (planar intersections only), `partition.brep`,
  `contacts.json` (post-partition IDs) and `workflow.json` before running
  `meshflow run NEW_DIRECTORY/workflow.json FRESH_CASE --product`.
  A list of unconfirmed intersections is NOT a mesh interface. Overlap,
  significant volume change, invalid solid, changed adjacency on BREP reload or
  a disconnected graph stops automatic generation. Do not reuse original face
  IDs against a partitioned body. Explicit hand-authored recipes are separate
  from the auto-plan gate and can intentionally represent disconnected zones.
* `selection.name` remains the lookup key for BCs, sizes and layers. For a single
  identified CAD face, `patch_name` controls the exported name. Colliding aliases
  are errors. A multi-face selection is not an instruction to collapse ports.
* `manifest.status`, `quality_status`, `product_status` and `exports_complete`
  serve different purposes. Missing requested exports make `run` fail. A plain
  `run` retains the old native acceptance semantics; `run --product`, `check
  <polyMesh> --product` and `quality <polyMesh> --product --json report.json`
  additionally require FV face support/skew and interior full-rank stencils.
  A warning is not a clean pass. `external_verdict: not_evaluated` requires
  independent evidence. Read `Mesh OK.` and `End`, not just the OF exit code.
* For multi-region assembly inspect `product_checks.json` for each zone and
  the assembled mesh when present. Isolated raw zones are not the QFlux product.
  `--trace-stages DIR` preserves one subdirectory per region and a separate
  `refinement` subdirectory when the existing automatic refinement path triggers.
  The attached, pre-rim, post-closure and final stages are distinct. A run with
  `--no-optional-repair` still performs mandatory topology work and the selected
  engine's own optimization; compare recipe, port constraints and parent hashes.

## Repeatable validation

```powershell
# $py, $exe, $kit, $history, $reg, $batch, $previous, $single, $multi and
# $zone are explicit local inputs. See STEP_REGRESSION.md for dependencies.
$env:MESHFLOW_BACKEND_WORKER = Join-Path (Split-Path $exe) 'backends/worker.py'
& $py -B tests/regress_step.py $kit $batch --exe $exe --compare $previous --jobs 2 --foam14 FanOF14
& $py -B tests/fv_regression.py "$kit/runs/$batch" "$reg/fv-$batch"
& $py -B tests/regress_mambo.py $exe $history "$reg/mambo-$batch" --jobs 1
& $py -B tests/verify_region_layers.py $exe "$single/constant/polyMesh" "$multi/regions/$zone/constant/polyMesh" "$reg/v3-$batch"
```

The mandatory STEP suite is 13 models × 2 fixed modes with a 240 s execution
watchdog. Validate all 26 receipts, `audit.json` or `audit_error.json`, products,
external logs and per-wall before/after values. The MAMBO history directory
contains `results.json` plus 75 unchanged per-model recipes referring to the
original STEP files. Its replay checks polyMesh and reports strict product
outcomes separately. Record `auto_refine_factor` from the manifest when present;
a refined result is not a first-attempt success at the requested size.

`fv_regression.py` integrates projected polygon centroids and signed cell moments
from polyMesh. It records both signed distances, the count and area fraction of
faces above 65 degrees, the count above 80, and the normalized error of the
uncorrected Green–Gauss gradient of (x,y,z) against the identity. The exact-face
reference isolates the effect of interpolation. QR uses distinct cell neighbours,
one exact Dirichlet value per boundary face and coordinates normalized by the
cube root of the cell volume. The six quadratic Hessian modes form an orthonormal
basis; equal and inverse-distance-squared least squares report RMS gradient errors
and P50/P95/P99. Bad stencils are excluded explicitly, not regularized. This is
an operator diagnostic, not a CFD accuracy test. Use NumPy 2.x. The first
independent implementation and checks were documented in the 2026-12-26 MeshFlow
quality review; it is not a dependency of the script.

`verify_region_layers.py` checks v3 header counts, positive column depth, wall/owner
incidence, oriented face cycles, transition IDs and polygon stack identities even
when face ordering changes. The C++ reader additionally traverses each layer and
checks the actual cap/side topology. The geometry regression includes two ports
(50 + 30 mm²) on one 100 mm² face and a 20 mm² wall. GUI regressions cover
saving an edited subset without meshing and generating a connected pair.
