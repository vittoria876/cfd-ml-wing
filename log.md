# Project log — CFD + ML wing project

## 2026-10-23 — Setup and first run (airFoil2D tutorial)

**Goal:** Install the tools and run a first 2D airfoil simulation.

**Setup**
- OpenFOAM v2512 on Ubuntu (WSL2), ParaView 6.2.0 on Windows
- Case: `airFoil2D` tutorial, solver simpleFoam, run on 8 cores
- Freestream: |U∞| ≈ 26 m/s, angle of attack ≈ 8°

**Results**
- Stagnation point: Cp ≈ +1.0, matches theory (sanity check passed)
- Suction peak on upper surface: Cp ≈ −2.3

![Pressure field](2026-10-23_airfoil_pressure.png)

**Observations**
- The tutorial mesh is coarse (individual cells visible), so I need
  a mesh independence study for my own case
- OpenFOAM's pressure is kinematic (p/ρ), so Cp = p / (½U∞²)

**Issues and fixes**
- Ubuntu had no internet: fixed with `networkingMode=mirrored`
  in `.wslconfig`, then `wsl --shutdown`

**Next step:** build my own NACA 0012 case and compare CL/CD
with experimental data

## 2026-10-23 — NACA 0012 validation: conditions and reference data
- Reference case: NASA TMR "2D NACA 0012 Airfoil Validation"
- Conditions: M = 0.15, Re = 6×10⁶, α = 0°, 10°, 15°
- OpenFOAM inputs: c = 1 m, U∞ = 52 m/s, ν = 8.67×10⁻⁶ m²/s
- CL/CD reference: Ladson, NASA TM 4074 (1988), tripped, Re = 6×10⁶
  → matches fully turbulent RANS
- Cp reference: Gregory & O'Reilly, R&M 3726 (1970), tripped, Re = 3×10⁶
  → better resolved suction peak; Re mismatch affects drag (~10%), not lift much
- Files saved in [references/](references/)

- Airfoil definition: NASA TMR modified NACA 0012 (sharp trailing edge at x = 1):

  $$y = \pm 0.594689181 \left[ 0.298222773\sqrt{x} - 0.127125232x - 0.357907906x^2 + 0.291984971x^3 - 0.105174606x^4 \right]$$

- Check: at x = 1 the bracket sums to exactly 0, so the trailing edge is closed
- NASA's own points file for this airfoil also saved in [references/](references/)

- Geometry script [scripts/naca0012.py](scripts/naca0012.py): 399 points, cosine spacing.
  Check: max thickness 0.1190 at x = 0.297 ✓ (= 0.12 / 1.0089, NASA rescaling)
- Coordinates: [scripts/naca0012_tmr.dat](scripts/naca0012_tmr.dat)

![NACA 0012 geometry](scripts/naca0012_tmr.png)

- Mesh sizing ([scripts/yplus.py](scripts/yplus.py)): target y⁺ ≈ 1 (wall-resolved k-ω SST)
  → first cell ≈ 4.5×10⁻⁶ m, BL thickness ≈ 0.016 m, ~46 layers at growth 1.15
  (flat-plate estimates, to be checked with yPlus after first run)

- Mesh ([scripts/mesh_naca0012.py](scripts/mesh_naca0012.py)), gmsh 4.14:
  - Hybrid mesh: quad inflation layers at the wall, triangles elsewhere
  - Far field: circle, R = 100 chords
  - Airfoil: 150 points per surface, clustered at LE and TE
  - Boundary layer: 46 layers, first cell 4.46×10⁻⁶ m, growth 1.15
  - One cell thick in z (OpenFOAM 2D), front/back to be set as `empty`
  - Result: 13,674 hex (BL) + 21,966 prisms ≈ 35,600 cells
  - Check: hex count ≈ 300 surface points × 46 layers ✓
  - Note: 1 trihedron at the TE fan, may need fixing for OpenFOAM

![Mesh overview](scripts/naca0012_mesh_overview.png)
![Leading edge layers](scripts/naca0012_mesh_LE.png)

### Mesh

**Attempt 1: hybrid mesh with gmsh** ([scripts/mesh_naca0012.py](scripts/mesh_naca0012.py))
- Quad inflation layers at the wall (46 layers, first cell 4.46×10⁻⁶ m, growth 1.15),
  triangles elsewhere, far field R = 100c
- gmshToFoam failed: the TE fan created a trihedron cell (unsupported in OpenFOAM);
  without the fan, 67 internal faces were unmatched (non-conforming mesh at the sharp TE)

**Attempt 2: structured C-mesh with gmsh** ([scripts/mesh_naca0012_cmesh.py](scripts/mesh_naca0012_cmesh.py))
- 4 transfinite blocks, all quads
- gmshToFoam failed again: gmsh produced inverted and collapsed cells in the very thin
  wake/outlet cells, which gmshToFoam couldn't repair

**Final: structured C-mesh with blockMesh** ([scripts/make_blockmesh_naca0012.py](scripts/make_blockmesh_naca0012.py))
- Built directly in OpenFOAM, no conversion step
- 6 blocks (each surface split at x ≈ 0.3), far field: semicircle R = 100c around the TE,
  wake 100c long
- Cells: 60 (LE→split) + 90 (split→TE) per surface, 120 wall-normal, 100 along the wake
  → 60,000 hex
- Spacing: first wall cell 4.4×10⁻⁶ m (y⁺ ≈ 1 target), 1 mm along the surface at LE and TE
- Patches set directly: airfoil (wall), farfield (patch), frontAndBack (empty)

**checkMesh**
- 60,000 hex, 1 region, all topology checks OK, no negative volumes
- Max non-orthogonality 68° (avg 14.7°), max skewness 0.18
- Only failed check: high aspect ratio (max ~2×10⁶, 7,184 cells), expected for a
  wall-resolved mesh; worst cells far downstream along the wake cut

![C-mesh overview](scripts/naca0012_cmesh_overview.png)
![Leading edge close-up](scripts/naca0012_cmesh_LE.png)

**Lesson learned:** for 2D structured meshes in OpenFOAM, blockMesh is more robust
than gmsh + gmshToFoam, because there's no conversion step to break

### Case setup ([scripts/setup_case.py](scripts/setup_case.py))
- One script writes a complete case for any angle of attack:
  `python3 setup_case.py --alpha <deg>` → `cases/naca0012_a<deg>/`
- Solver: simpleFoam (steady, incompressible), k-ω SST, second-order schemes
  (linearUpwind for U, k, ω)
- Freestream: U∞ = 52 m/s at angle α, ν = 8.67×10⁻⁶ m²/s
- Turbulence farfield (NASA TMR SST recommendation, a∞ = U∞/M = 347 m/s):
  k∞ = 9×10⁻⁹ a∞² ≈ 1.08×10⁻³ m²/s², ω∞ = 10⁻⁶ a∞²/ν ≈ 1.39×10⁴ 1/s
  → νt/ν ≈ 0.009
- Boundary conditions:
  - airfoil: noSlip, k = 10⁻¹⁰, omegaWallFunction, nutLowReWallFunction (y⁺ ≈ 1)
  - farfield: freestreamVelocity / freestreamPressure, inletOutlet for k and ω
  - frontAndBack: empty (2D)
- Outputs: CL/CD every iteration (forceCoeffs, Aref = 1 m², lRef = 1 m),
  y⁺ on the wall, residuals
- First run: α = 0° (sanity check: CL must be ≈ 0)

- First run (α = 0°) diverged after ~25 iterations: violent start (CD jumped
  2.4 → −8.5 in 3 iterations), then k and ω went negative ("bounding"),
  eddy viscosity exploded, floating point crash in the pressure solver
- Fix: two-stage run. Stage 1 (0–1500): first-order upwind, relaxation
  p 0.3 / U 0.5 / k,ω 0.5 for stability. Stage 2 (1500–6000): second-order
  linearUpwind for accuracy, continuing from stage 1

- Stage 1 still diverged (no k/ω bounding this time). Debug run (25 iterations,
  written every iteration) located the blow-up at the far field above/below
  x ≈ 0–1: U reached 2×10⁸ m/s where blocks 1/2 and 3/4 meet
- Cause: cell-size jumps between neighboring blocks at the far field
  (~300× between blocks 1 and 2, ~1000× between block 2 and the wake block),
  not caught by checkMesh, which only checks cells individually
- Mesh fix: outer split point placed so the arc is shared in proportion to the
  surface (~151°), curved split lines leaving the wall at right angles,
  separate gradings for far-field lines vs the wake cut (edgeGrading),
  50 + 100 surface cells so sizes match at the split
- Lesson: check cell-size ratios between neighbors across the whole domain,
  not just near the airfoil

- Stage 1 at 1500 iterations was not converged, not wrong: CD and CL
  moving steadily toward physical values (CD −51 → −0.42, CL +33 → −2.1),
  p residual still 2×10⁻³. Slow decay of the artificial circulation from the
  start-up transient in the large domain (p relaxation 0.3)
- Continued stage 1 to 4000 iterations
- Stage 1 continued to 4000: smooth, steady convergence but very slow
  (CD 0.069 → 0.027 and CL −0.28 → −0.09 over 1100 iterations).
  The CL asymmetry was a slowly decaying leftover from the start-up
- Stage 2 from 4000: second-order schemes + SIMPLEC (consistent yes),
  relaxation U 0.9, k/ω 0.7, no p relaxation, to speed up convergence

- Reference ([Ladson, NASA TM 4074, 1988](https://ntrs.nasa.gov/citations/19880019495);
  data: [references/CLCD_Ladson_expdata.dat](references/CLCD_Ladson_expdata.dat)),
  Re = 6×10⁶, tripped, 3 grit sizes:
  α ≈ 0°: CD = 0.0080–0.0081, CL ≈ −0.01 (experimental offset; CFD should give 0)
  α ≈ 10°: CL = 1.071–1.081, CD = 0.0117–0.0120
  α ≈ 15°: CL = 1.513–1.528, CD = 0.0179–0.0190
  Stall between 17° and 18° (CL drops, CD jumps to ~0.19)
- α = 0° at iteration 4500: CD = 0.0086 (+6% vs Ladson, still converging), CL ≈ 0

### Result α = 0°
- Stage 2 run to 8000: forces stable, p residual plateaued at ~2.4×10⁻³
  (small persistent unsteadiness, likely in the wake) → forces averaged
  over iterations 6000–8000
- CD = 0.00844 ± 0.00006 (CFD) vs 0.00808 (Ladson, mean of 5) → +4.5%
- CL = 0.0026 (CFD) vs ≈ −0.01 (Ladson, experimental offset)
- y⁺ on airfoil: min 0.08, max 0.63, average 0.43 ✓ (target ≤ 1)
Takeaways from this phase: see [lessons-learned.md](lessons-learned.md)

### Mesh redesign (single-block C-grid)
- α = 10° diverged within ~60 iterations. The blow-up was located near the LE,
  lower side (U ≈ 7×10⁴ m/s by iteration 27; y⁺ max 1239)
- Mesh quality fields (`checkMesh -writeFields '(cellVolumeRatio ...)'`) showed
  size jumps up to ~25× along the block boundaries: the curved split lines
  (x ≈ 0.3) and the vertical line through the TE. The lower split line passes
  exactly where the α = 10° blow-up started
- Root cause: in the 6-block layout, the front block fans out around the LE while
  the rear blocks are narrow strips. Cell sizes can be matched at the wall and at
  the far field, but not in between, so any fan/strip junction creates jumps
- New approach ([scripts/make_cmesh_naca0012.py](scripts/make_cmesh_naca0012.py)):
  single-block C-grid computed in Python and written directly in OpenFOAM format
  (no blockMesh, no conversion)
  - Inner C: wake → lower surface → LE → upper surface → wake; outer C: straight
    far-field lines + semicircle (R = 100c) around the TE
  - Grid lines start normal to the wall and bend into straight lines
  - Wake cut points merged; first cell 4.46 µm on the wall, growing to 5 mm
    along the wake cut at the outlet
  - Built-in check: positive cell areas + worst neighbour size ratio
- α = 0° to be rerun on the new mesh (old result CD = 0.00844 as a sanity check)
- First version refused to write: 192 inverted cells. Cause: grid lines started
  along the surface normal everywhere; near the TE the normals tilt ~7° backward
  while the wake lines are vertical, so lines 1 mm apart crossed within ~2 cm.
  Fix: straight grid lines near the TE (surface is almost flat there), wall-normal
  start blended in from 0.1 to 0.4 chords ahead of the TE
- The built-in check worked as intended: the bad mesh was never written
- Second version written: 60,000 cells, all areas positive
  - Worst neighbour size ratio 0.50 (old mesh: 0.04), located in the far wake
    near the outlet → size jumps solved
  - checkMesh: non-orthogonality max 84°, avg 8°; 450 faces > 70°
    → locating them before running
  - Max aspect ratio ~10⁵ (5220 cells above the threshold)
- Threshold filter (nonOrthoAngle > 70°) located the 450 bad faces: 502 cells
  along the wake cut, x ≈ 8–77, within 4 mm of the cut
- Cause: first cell height growing along the wake (4.46 µm → 5 mm) makes the
  extremely flat wake cells slightly wedge-shaped; in cells that flat, the
  cell centre shifts sideways more than the cell height → up to 84°
- Fix: constant first cell height along the wake (h_out = first_cell),
  so wake cells are perfect rectangles
- Final mesh (constant wall-normal first cell along the wake):
  60,000 hex cells, worst neighbour size ratio 0.77, non-orthogonality
  max 65° / avg 4°, skewness 0.18; only failed check = aspect ratio
  (max ~2×10⁶, flat rectangular wake cells, expected)
- Old α = 0° result kept in cases/naca0012_a0_oldmesh for comparison
- Rerunning α = 0° and α = 10° in parallel on the new mesh (stage 1 to 2000)
- α = 10° on the new mesh: stable (no crash; on the old mesh it diverged in 60 iterations)
- Stage 1 to 2000: decaying oscillation from the start-up transient
  (CL −2600 at iteration 100 → swings of ±10 by 2000), continuity errors ~5×10⁻⁵
  → continuing stage 1 to 4000
- α = 0° on the new mesh: CD = 0.0124, CL = 0.036 at end of stage 1 (2000);
  much faster than on the old mesh (CD = −0.42 at 1500) → stage 2 started
- α = 0° stage 2 on the new mesh: CD = 0.00793 at iteration 4200
  (−1.8% vs Ladson 0.00808; old mesh gave +4.5%), still converging
- α = 10° stage 1 from uniform flow did not settle (CL swinging ±10 at 2000,
  +40 at 4000) → kept as naca0012_a10_try1
- New start for α = 10°: initialised from the α = 0° solution with
  `mapFields ../naca0012_a0 -consistent -sourceTime latestTime`
  (developed boundary layer and wake instead of a uniform field)

### Result α = 0° (single-block C-grid)
- Stage 1 (first order) to 2000, stage 2 (second order + SIMPLEC) to 8000
- CD = 0.00787 ± 0.00001 (average 6000–8000) vs 0.00808 (Ladson) → −2.6%
- CL = −0.00001 (≈ 0, as expected)
- y⁺ on airfoil: min 0.17, max 0.73, average 0.51 ✓
- Comparison with old 6-block mesh: CD 0.00844 ± 0.00006 (+4.5%) → new mesh
  is closer to experiment and 6× steadier (the old wobble was mesh-related)
- CD differs by ~7% between two meshes of similar size → mesh independence
  study needed to find the mesh-converged value

### Result α = 10° (single-block C-grid)
- Initialised from the α = 0° solution (mapFields); stage 1 to 1500,
  stage 2 (second order + SIMPLEC) to 8000
- CL = 1.0656, CD = 0.01213 (average 6000–8000, fully steady)
- Ladson measured at 10.10°, 10.12°, 10.18° → corrected to 10.00° using his
  local slopes (dCL/dα ≈ 0.10/deg, dCD/dα ≈ 0.0008/deg):
  CL ≈ 1.063, CD ≈ 0.0117
- CL +0.2%, CD +3.7% vs Ladson
- y⁺ on airfoil: min 0.05, max 1.63, average 0.56
  (max > 1 near the LE suction peak, as expected at 10°; still acceptable for SST,
  to be checked in the mesh study)

- α = 15°: initialised from the converged α = 10° solution
  (chain 0° → 10° → 15°, increasing angle like the experiment)

### Result α = 15° (single-block C-grid)
- Initialised from the converged α = 10° solution (mapFields); stage 1 to 1500,
  stage 2 (second order + SIMPLEC) to 8000
- CL = 1.4972, CD = 0.02110 (average 6000–8000, fully steady)
- Ladson measured at 15.24°–15.27° → corrected to 15.00° using local slopes
  (dCL/dα ≈ 0.073/deg, dCD/dα ≈ 0.0017–0.0029/deg): CL ≈ 1.500, CD ≈ 0.0179
- CL −0.2%, CD +18% vs Ladson
- y⁺ on airfoil: min 0.03, max 2.12, average 0.57
- Drag overprediction near stall: expected weak spot of RANS (trailing-edge
  boundary layer close to separation); to be checked against NASA's SST results
  from other codes and in the mesh independence study

### Setup used for the validation results (α = 0°, 10°, 15°)
- Mesh: [scripts/make_cmesh_naca0012.py](scripts/make_cmesh_naca0012.py)
  (commit 8d2a727)
  (single-block C-grid, final version with constant first cell along the wake)
  - 150 cells per surface, 100 along the wake, 120 wall-normal → 60,000 cells
  - First cell 4.46×10⁻⁶ m (wall and wake cut), 1 mm along the surface at LE/TE
  - Far field: R = 100c semicircle around the TE, wake 100c
- Case setup: [scripts/setup_case.py](scripts/setup_case.py)
  (k-ω SST, NASA TMR farfield turbulence, two-stage run: first order → second order + SIMPLEC)
- Initialisation: 0° from uniform flow; 10° from 0°; 15° from 10° (mapFields)
- Software: OpenFOAM v2512, ParaView 6.2.0

### Summary of force validation
| α | CL (CFD) | CL (Ladson) | ΔCL | CD (CFD) | CD (Ladson) | ΔCD |
|---|---|---|---|---|---|---|
| 0° | 0.0000 | ≈ 0 | – | 0.00787 | 0.00808 | −2.6% |
| 10° | 1.0656 | 1.063 | +0.2% | 0.01213 | 0.0117 | +3.7% |
| 15° | 1.4972 | 1.500 | −0.2% | 0.02110 | 0.0179 | +18% |

- Freestream turbulence values confirmed against NASA's CFL3D SST reference
  setup: k/a∞² = 9×10⁻⁹, ω·μ∞/(ρ∞·a∞²) = 10⁻⁶ (same as setup_case.py)
- Note: NASA's lifting results use a point-vortex farfield correction and
  ~500c grids; this setup uses a 100c farfield without correction

### Comparison with NASA's SST results (TMR, 897×257 grid)
- Codes: CFL3D, FUN3D, NTS (SSTm; NASA notes SST/SSTm give very close results);
  freestream Tu = 0.052%, νt/ν = 0.009 (same as this setup)

| | This CFD | NASA SST (avg of 3 codes) | Δ | Ladson |
|---|---|---|---|---|
| CL 10° | 1.0656 | 1.0794 | −1.3% | ≈ 1.063 |
| CL 15° | 1.4972 | 1.5092 | −0.8% | ≈ 1.500 |
| CD 0° | 0.00787 | 0.00809 | −2.7% | 0.00808 |
| CD 10° | 0.01213 | 0.01247 | −2.7% | ≈ 0.0117 |
| CD 15° | 0.02110 | 0.02227 | −5.3% | ≈ 0.0179 |

- The +18% drag at 15° vs experiment is a property of the SST model:
  NASA's codes overpredict it by ~24%. This setup reproduces the model behaviour
- Agreement with NASA codes within 1–3% (5% for CD at 15°); NASA reports
  code-to-code spread of up to ~1% in lift and ~5% in drag
- Lift ~1% lower than NASA: consistent with compressibility (NASA codes at
  M = 0.15, this setup incompressible; Prandtl–Glauert factor 1/√(1−M²) ≈ 1.011
  → corrected CL 1.078 at 10°, 1.514 at 15°). Other contributors: coarser grid
  (60k vs ~230k cells), 100c farfield without point-vortex correction
- NASA: their results are "representative, not truth" (no thorough grid study)
- Downloaded n0012cp_cfl3d_sst.dat (Cp) and n0012clcd_cfl3d_sst.dat
  into references/ for the Cp comparison

### Mesh independence study
- Three levels, refinement factor 2 in each direction (all spacings scaled together):
  coarse ≈ 15k cells (first cell 8.9 µm), medium 60k (4.46 µm, validated),
  fine 240k (2.2 µm)
- [scripts/make_cmesh_naca0012.py](scripts/make_cmesh_naca0012.py) now takes
  `--refine` (0.5 / 1 / 2) and `--case`; default = validated medium mesh
- Coarse and fine runs initialised from the converged medium solution at the
  same angle (`mapFields -consistent` between different meshes) → independent
  runs, no start-up transient
- setup_case.py: new `--name` option; status.sh accepts case names
- Meshes generated: coarse 15,120 / medium 60,000 / fine 240,000 cells
  - Worst neighbour size ratio: 0.59 / 0.77 / 0.88
  - Max non-orthogonality: 82° (24 faces > 70°) / 65° / 31°
    → coarse mesh to be checked (likely where grid lines turn from
    wall-normal to straight; same turn over fewer cells = larger angle)
- Fine runs (α = 0°, 10°, 15°) started, initialised from the medium solutions
- Coarse mesh: the 30 cells > 70° are in a thin band just ahead of the TE
  (x = 0.975–1), reaching the far field (y = ±100): skinny far-field columns
  (~2 mm wide, tens of m tall) where small misalignments between neighbouring
  grid lines give large angles. Worse on coarse because growth ratios are ~the
  square of the medium ones (82° → 65° → 31° with refinement)
- Accepted: 30 of 15,000 cells, in near-uniform flow; run and check convergence
- Coarse runs started (initialised from the medium solutions)
- Coarse α = 15°: stage 2 was launched while stage 1 was still running →
  two simpleFoam processes in the same case (stage 1 picked up the new
  settings via runTimeModifiable and ran to 6000). Result discarded,
  rerun with both stages chained (`stage1 && switch && stage2`)
- Coarse results α = 0°, 10° (average 4000–6000):
  CD = 0.00800, CL ≈ 0 | CD = 0.01123, CL = 1.0693
- Coarse y⁺ max: 1.43 (0°), 3.32 (10°), 4.46 (15°) → about 2× medium,
  close to the sublayer edge (~5) at 15°
- Coarse α = 15° clean rerun: CD = 0.02040, CL = 1.4821 (same as the
  double run to 4 digits → that result wasn't affected, but the clean one is used)
- Coarse results complete:
  | α | CL | CD | y⁺ max |
  | 0° | ≈ 0 | 0.00800 | 1.43 |
  | 10° | 1.0693 | 0.01123 | 3.32 |
  | 15° | 1.4821 | 0.02040 | 4.46 |

### Mesh independence study results (average over last 2000 iterations)
| | Coarse (15k) | Medium (60k) | Fine (240k) | Medium → fine |
|---|---|---|---|---|
| CD 0° | 0.00800 | 0.00787 | 0.00793 | +0.8% |
| CL 10° | 1.0693 | 1.0656 | 1.0609 | −0.4% |
| CD 10° | 0.01123 | 0.01213 | 0.01263 | +4.1% |
| CL 15° | 1.4821 | 1.4972 | 1.4903 | −0.5% |
| CD 15° | 0.02040 | 0.02110 | 0.02208 | +4.6% |
| y⁺ max (0/10/15°) | 1.4/3.3/4.5 | 0.7/1.6/2.1 | 0.4/0.8/1.1 | |

- Lift mesh-independent (< 0.5% medium → fine)
- Drag at 10°/15° still increases ~4–5% medium → fine; ~1% at 0°
- Convergence not monotonic for all quantities (coarse level compromised:
  y⁺ up to 4.5, skewed far-field cells near TE) → Richardson extrapolation
  not reliable; medium–fine difference used as uncertainty:
  ±0.5% lift, ±5% drag at higher angles (medium mesh)
- Fine mesh vs NASA SST codes (similar grid size): CD within 1–2%
  (+1.3% at 10°, −0.9% at 15°), CL −1.3 to −1.7% (mostly compressibility)
  → refinement converges toward NASA's SST results: setup reproduces the model
- Medium mesh's good drag agreement with Ladson at 10° was partly error
  cancellation (mesh error −4% offsetting SST model error); fine mesh:
  CD +8% (10°), +23% (15°) vs experiment, consistent with NASA's codes
- Decision: medium mesh for the ML dataset (lift ±0.5%, drag ±5%,
  1/4 the cost of fine); surrogate accuracy limited accordingly

### Cp distributions (scripts: [extract_cp.py](scripts/extract_cp.py),
[plot_cp.py](scripts/plot_cp.py))
- Cp from the wall-adjacent cells, Cp = p / (½U∞²), compared with
  Gregory & O'Reilly (exp., upper surface, Re = 2.88M) and CFL3D SST (NASA)
- Medium and fine meshes indistinguishable at all angles → Cp mesh-independent
- Results on top of CFL3D on both surfaces, at all angles
- Very good agreement with experiment, including the suction peaks
  (Cp ≈ −5.5 at 10°, ≈ −10.5 at 15°)
- Small differences: suction peak slightly below CFL3D at 10°/15° (consistent
  with ~1% compressibility effect); at 0° experiment shows slightly stronger
  mid-chord suction than both CFD codes (lower Re, digitized data); TE Cp at 0°
  0.25 vs 0.17 (NASA notes high numerical error near the TE)

![Cp comparison](results/cp_all.png)

#### How to read the Cp plots
- **Axes:** x/c = position along the chord (0 = leading edge, 1 = trailing edge);
  Cp = (p − p∞) / (½ρU∞²)
  - Cp = 1: stagnation point (flow at rest, maximum pressure)
  - Cp = 0: freestream pressure
  - Cp < 0: suction (flow faster than freestream, Bernoulli)
- **Vertical axis inverted** (standard convention): suction plotted upwards,
  so the upper surface curve is on top
- **Lift = area enclosed between the upper and lower surface curves**

#### α = 0°
- Stagnation point (Cp = 1) exactly at the leading edge
- Flow accelerates around the nose → minimum Cp ≈ −0.4 at x/c ≈ 0.1,
  then gradual pressure recovery toward the trailing edge
- Upper and lower surfaces identical (curves overlap) → no lift (CL ≈ 0)

#### α = 10° and 15°
- Upper surface: strong suction peak at the leading edge
  (Cp ≈ −5.5 at 10°, ≈ −10.5 at 15° → local speed ≈ 2.5–3.4 × U∞),
  then pressure recovery toward the trailing edge
- Lower surface: stagnation point moves slightly behind the leading edge
  onto the lower side; mostly small positive Cp
- Both curves meet at the trailing edge (Kutta condition)
- Most of the lift comes from the first 20–30% of the chord, where the
  curves are furthest apart; the enclosed area grows from 10° to 15°,
  consistent with CL 1.07 → 1.50
- At 15° the pressure recovery after the suction peak is much steeper
  (adverse pressure gradient): the upper-surface boundary layer slows and
  thickens, approaching separation → close to stall (~17° in Ladson's data),
  and the hardest case for drag prediction

#### What the comparison shows
- Medium and fine meshes indistinguishable → Cp mesh-independent
- Results lie on CFL3D (NASA) on both surfaces and on the experiment
  (upper surface only) → setup reproduces both
- Relevance for the project: a race car wing is the same flow inverted,
  with the suction side facing the ground (downforce). In ground effect the
  suction peak becomes stronger, as the ground accelerates the flow under the wing

![Cp α = 0°](results/cp_alpha0.png)
![Cp α = 10°](results/cp_alpha10.png)
![Cp α = 15°](results/cp_alpha15.png)

### Validation complete
- Forces (3 angles) vs experiment and NASA SST codes, mesh independence study,
  y⁺ verified, Cp distributions → setup validated
- Medium mesh chosen for the dataset: lift ±0.5%, drag ±5% (vs fine mesh)

### SST sweep results (0–19°, medium mesh) ([scripts/compare_forces.py](scripts/compare_forces.py))
- CL within ±0.6% of Ladson from 6° to 17°; CL_max ≈ 1.63 at 18° (exp. ≈ 1.61–1.63 at ~17°)
- Low-angle CL "errors" (+3.2% at 2°) = constant offset ~0.008 ≈ Ladson's
  experimental offset at 0° (−0.009), not a model error
- Stall not predicted: SST levels off at 18–19° while the experiment drops
  to CL ≈ 1.0–1.2 → CL +40–60%, CD 5–10× too low post-stall
- CD error in three regimes: −3 to +7% (0–10°, within experimental scatter ±4%),
  steep rise 10–14° (4 → 18%), plateau ~18–19% (14–17°)
- CD error correlates with CL/CL_max: grows from ~0.65–0.7, saturates ~0.9
- Medium mesh underpredicts CD by ~4–5% at high α (mesh study)
  → true SST error at 14–17° ≈ +23%, consistent with NASA's codes
- Convergence: CL std ~1e-6 up to 15°; ~1e-3–1e-4 at 16–19° (forces not fully
  settled when residual targets were reached → flow approaching unsteady)
- Implication for ML: CD error smooth and systematic → learnable correction;
  CL error is a stall-onset problem → needs uncertainty / regime detection

| α | CL (CFD) | CL (Ladson) | ΔCL | CD (CFD) | CD (Ladson) | ΔCD | CL std |
|---|---|---|---|---|---|---|---|
| 0° | 0.0000 | −0.0088 | – | 0.00786 | 0.00808 | −2.7% | 1.3e-6 |
| 2° | 0.2186 | 0.2118 | +3.2% | 0.00799 | 0.00817 | −2.2% | 9.2e-7 |
| 4° | 0.4366 | 0.4283 | +1.9% | 0.00843 | 0.00838 | +0.7% | 1.2e-6 |
| 6° | 0.6522 | 0.6462 | +0.9% | 0.00921 | 0.00858 | +7.3% | 7.6e-7 |
| 8° | 0.8627 | 0.8589 | +0.4% | 0.01040 | 0.00999 | +4.2% | 1.9e-6 |
| 10° | 1.0656 | 1.0628 | +0.3% | 0.01213 | 0.01169 | +3.8% | 4.3e-6 |
| 11° | 1.1619 | 1.1598 | +0.2% | 0.01331 | 0.01234 | +7.9% | 1.8e-7 |
| 12° | 1.2548 | 1.2546 | 0.0% | 0.01471 | 0.01297 | +13.4% | 1.1e-7 |
| 13° | 1.3438 | 1.3423 | +0.1% | 0.01640 | 0.01416 | +15.8% | 8.3e-8 |
| 14° | 1.4250 | 1.4253 | 0.0% | 0.01849 | 0.01562 | +18.4% | 5.6e-8 |
| 15° | 1.4972 | 1.5004 | −0.2% | 0.02110 | 0.01792 | +17.7% | 2.3e-7 |
| 16° | 1.5602 | 1.5649 | −0.3% | 0.02453 | 0.02085 | +17.6% | 3.6e-4 |
| 17° | 1.6050 | 1.6150 | −0.6% | 0.02937 | 0.02464 | +19.2% | 2.2e-3 |
| 18° | 1.6304 | post-stall | – | 0.03630 | post-stall | – | 1.5e-3 |
| 19° | 1.6228 | post-stall | – | 0.04740 | post-stall | – | 1.5e-3 |

*Ladson values: mean of the three grit sizes, interpolated to the CFD angles
(not interpolated across the stall jump, so no comparison above 17°).
CFD values: averaged over the last 1000 iterations. Full data:
[results/sweep_sst.csv](results/sweep_sst.csv)*

![SST sweep](results/sweep_sst.png)

### Drag split and separation near stall (SST) ([scripts/analyze_stall.py](scripts/analyze_stall.py))
| α | CD | CD pressure | CD viscous | Pressure share | x_sep/c |
|---|---|---|---|---|---|
| 0° | 0.00786 | 0.00133 | 0.00653 | 17% | attached |
| 4° | 0.00843 | 0.00197 | 0.00647 | 23% | attached |
| 8° | 0.01040 | 0.00418 | 0.00623 | 40% | attached |
| 10° | 0.01213 | 0.00611 | 0.00602 | 50% | attached |
| 12° | 0.01471 | 0.00893 | 0.00579 | 61% | attached |
| 14° | 0.01849 | 0.01301 | 0.00548 | 70% | attached |
| 15° | 0.02110 | 0.01580 | 0.00530 | 75% | 0.997 |
| 16° | 0.02450 | 0.01940 | 0.00510 | 79% | 0.964 |
| 17° | 0.02923 | 0.02434 | 0.00489 | 83% | 0.892 |
| 18° | 0.03617 | 0.03153 | 0.00464 | 87% | 0.788 |
| 19° | 0.04723 | 0.04289 | 0.00434 | 91% | 0.651 |

- Viscous drag nearly constant (slowly decreasing: thicker boundary layer under
  adverse pressure gradient); pressure drag grows ~10× and dominates above 10°
  → SST's drag error is in the pressure part (boundary layer displacement near the TE)
- SST separation: attached up to 14°, trailing-edge separation from 15°, moving
  forward gradually (x_sep/c = 0.65 at 19°) → gradual trailing-edge stall,
  explains the smooth rounding of the lift curve
- Upper-surface suction peak keeps growing up to 19° (Cp ≈ −14): no leading-edge
  collapse, unlike the experiment's abrupt stall
- The CD error grows from 10–11°, but SST shows no separation until 15°
  → most of the error comes from the attached trailing-edge boundary layer being
  too thick, not from separation. Candidate indicator: adverse pressure gradient
  strength on the rear upper surface

![Stall analysis SST](results/stall_sst.png)
- Separation location from the CFD only (reversed near-wall flow on the upper
  surface); Ladson measured forces, not separation, so there is no experimental
  comparison for the NACA 0012. SST predicts trailing-edge separation onset at
  ~15–16° (first reversed cells at the TE at 15°, x_sep/c = 0.96 at 16°), moving
  forward to x_sep/c = 0.65 at 19°. Measured separation locations will be
  available for the NACA 4412 (Phase 1c)

### Hypothesis: what drives the drag error?
- Observation: the CD error vs Ladson rises from ~10–11°, but SST shows no
  separation until ~15–16° → for most of the error range the flow is attached
- Drag split: the growth is entirely in pressure drag (viscous drag nearly
  constant) → the error comes from the boundary layer near the trailing edge
  being too thick (displacement effect, reduced pressure recovery)
- That thickening is driven by the adverse pressure gradient on the rear
  upper surface (pressure rising from the suction peak back to the TE)
- Hypothesis: the CD error correlates better with the strength of that adverse
  pressure gradient than with α or CL/CL_max. If so, a correction based on it
  has a better chance of transferring to other airfoils (NACA 4412, race car
  wings), where the same α or CL/CL_max means a different flow
- How to test:
  - define an indicator from the CFD, e.g. the mean dCp/dx over the rear upper
    surface (x/c ≈ 0.5–0.95), or the total pressure rise from the suction peak to the TE
  - plot the CD error against it for SST, then for Spalart–Allmaras and SST with
    transition: does the relation hold across models?
  - repeat on the NACA 4412 (Phase 1c): does it hold for another geometry?

### Turbulence model comparison: setup
- setup_case.py now takes `--model SST | SA | SSTLM`
  (kOmegaSST / SpalartAllmaras / kOmegaSSTLM); case prefixes naca0012 / sa / sstlm
- Freestream values: SA ν̃∞ = 3ν (NASA TMR convention for CFL3D);
  SST-LM Re_θt∞ ≈ 1225 from the Langtry–Menter correlation at Tu ≈ 0.052%, γ∞ = 1
- Each SA/SST-LM case initialised from the converged SST case at the same angle
  ([scripts/run_model.sh](scripts/run_model.sh)) → angles independent
- Transition fields (Re_θt, γ) kept first order in stage 2 for robustness
- Note: SST-LM predicts laminar regions → compare with untripped data
  (Abbott & von Doenhoff), not with Ladson's tripped data
- New script [setup_case_models.py](scripts/setup_case_models.py): same setup as
  setup_case.py (used for the validation, unchanged), plus `--model SST | SA | SSTLM`

### NASA SA reference results (TMR, 7 codes: CFL3D, FUN3D, NTS, JOE, SUMB, TURNS, GGNS)
| | NASA SA (mean) | Range | NASA SST (mean of 3) | Ladson |
|---|---|---|---|---|
| CL 10° | 1.0935 | 1.089–1.100 | 1.0794 | ≈ 1.063 |
| CL 15° | 1.5518 | 1.545–1.564 | 1.5092 | ≈ 1.500 |
| CD 0° | 0.00817 | 0.00812–0.00830 | 0.00809 | 0.00808 |
| CD 10° | 0.01236 | 0.01225–0.01245 | 0.01247 | ≈ 0.0117 |
| CD 15° | 0.02127 | 0.02073–0.02159 | 0.02227 | ≈ 0.0179 |

- SA predicts more lift than SST (+1.3% at 10°, +2.8% at 15°), overpredicting
  the experiment at 15° by ~3.5%; SST matches lift better
- SA drag at 15° slightly lower than SST, but still ~19% above experiment
- Expected for this setup (incompressible, medium mesh): CL ~1–1.5% below
  NASA's, CD a few % below at high α
- Downloaded n0012clcd_cfl3d_sa.dat, n0012cp_cfl3d_sa.dat, n0012cf_cfl3d_sa.dat
  (and n0012cf_cfl3d_sst.dat) into references/

### Spalart–Allmaras sweep (0–19°, medium mesh)
- All 15 angles completed to 6000 iterations (initialised from the SST solutions)
- Check vs NASA SA (mean of 7 codes): CL −1.8% (10°), −1.7% (15°) (≈1.1% compressibility);
  CD +1.4% (0°), +2.6% (10°), +1.6% (15°) → setup consistent with NASA
- Unlike SST, SA drag on the medium mesh is slightly above NASA's (SST was below)
- SA vs SST: more lift at high α (+1.9% at 15°, +3.1% at 18°); CL_max ≈ 1.68 at 18°
  (exp. ≈ 1.62; SST 1.63) → SA overpredicts maximum lift
- SA also misses the stall (CL only −2% from 18° to 19°): both models fail the
  same way → limitation of steady RANS rather than of one model
- New comparison script for several models:
  [scripts/compare_models.py](scripts/compare_models.py)
  (compare_forces.py kept unchanged, as cited in the report)

### SST vs SA comparison ([scripts/compare_models.py](scripts/compare_models.py))
| α | CL SST | CL SA | CL Ladson | CD SST | CD SA | CD Ladson | ΔCD SST | ΔCD SA |
|---|---|---|---|---|---|---|---|---|
| 0° | 0.0000 | 0.0000 | −0.0088 | 0.00786 | 0.00828 | 0.00808 | −2.7% | +2.5% |
| 2° | 0.2186 | 0.2207 | 0.2118 | 0.00799 | 0.00843 | 0.00817 | −2.2% | +3.2% |
| 4° | 0.4366 | 0.4401 | 0.4283 | 0.00843 | 0.00888 | 0.00838 | +0.7% | +6.0% |
| 6° | 0.6522 | 0.6568 | 0.6462 | 0.00921 | 0.00968 | 0.00858 | +7.3% | +12.8% |
| 8° | 0.8627 | 0.8689 | 0.8589 | 0.01040 | 0.01090 | 0.00999 | +4.2% | +9.2% |
| 10° | 1.0656 | 1.0738 | 1.0628 | 0.01213 | 0.01269 | 0.01169 | +3.8% | +8.5% |
| 11° | 1.1619 | 1.1724 | 1.1598 | 0.01331 | 0.01385 | 0.01234 | +7.9% | +12.2% |
| 12° | 1.2548 | 1.2678 | 1.2546 | 0.01471 | 0.01525 | 0.01297 | +13.4% | +17.6% |
| 13° | 1.3438 | 1.3592 | 1.3423 | 0.01640 | 0.01694 | 0.01416 | +15.8% | +19.6% |
| 14° | 1.4250 | 1.4454 | 1.4253 | 0.01849 | 0.01902 | 0.01562 | +18.4% | +21.7% |
| 15° | 1.4972 | 1.5250 | 1.5004 | 0.02110 | 0.02163 | 0.01792 | +17.7% | +20.7% |
| 16° | 1.5602 | 1.5954 | 1.5649 | 0.02453 | 0.02504 | 0.02085 | +17.6% | +20.1% |
| 17° | 1.6050 | 1.6515 | 1.6150 | 0.02937 | 0.02977 | 0.02464 | +19.2% | +20.9% |
| 18° | 1.6304 | 1.6803 | post-stall | 0.03630 | 0.03719 | post-stall | – | – |
| 19° | 1.6228 | 1.6439 | post-stall | 0.04740 | 0.05217 | post-stall | – | – |

- Lift: SST within ±0.6% (6–17°); SA consistently high, growing with α
  (+1.0% at 10° → +2.3% at 17°), CL_max 1.68 vs exp. ≈ 1.62 → SST better for lift
- Neither model predicts the stall (CL drop 18→19°: SA −2.2%, SST −0.5%; exp. ~30–40%)
  → limitation of steady RANS, not of one model
- Drag error has the same shape in both models (rise 10→14°, plateau ~14–17°);
  SA shifted up by ~3–5 points everywhere (higher drag already in attached flow)
- The bump at 6° appears in both models → most likely in the experimental data
  (Ladson's 6° points slightly low), not in the CFD
- Common error shape across two models → systematic, predictable error:
  supports a learned correction based on a physical indicator
- Convergence: SA CL std 3–5e-5 at 15–19° (full 6000 iterations); SST's
  high-angle runs stopped early on residuals with forces still moving (std ~1e-3)
- SST remains the choice for the dataset

![SST vs SA](results/sweep_models.png)

### Drag split and separation, SA vs SST ([scripts/analyze_stall.py](scripts/analyze_stall.py), now `python3 analyze_stall.py <prefix>`)
| α | CD_visc SST | CD_visc SA | CD_press SST | CD_press SA | x_sep/c SST | x_sep/c SA |
|---|---|---|---|---|---|---|
| 0° | 0.00653 | 0.00690 | 0.00133 | 0.00138 | attached | attached |
| 10° | 0.00602 | 0.00629 | 0.00611 | 0.00638 | attached | attached |
| 13° | 0.00564 | 0.00580 | 0.01076 | 0.01113 | attached | 0.993 |
| 14° | 0.00548 | 0.00559 | 0.01301 | 0.01341 | attached | 0.966 |
| 15° | 0.00530 | 0.00536 | 0.01580 | 0.01625 | 0.997 | 0.929 |
| 16° | 0.00510 | 0.00510 | 0.01940 | 0.01991 | 0.964 | 0.868 |
| 17° | 0.00489 | 0.00484 | 0.02434 | 0.02491 | 0.892 | 0.788 |
| 18° | 0.00464 | 0.00455 | 0.03153 | 0.03262 | 0.788 | 0.667 |
| 19° | 0.00434 | 0.00423 | 0.04289 | 0.04793 | 0.651 | 0.504 |

- SA's constant drag offset vs SST is skin friction: viscous drag +5.7% at 0°
  (pressure drag nearly equal); at high α SA pressure drag also +3–4%
- SA separates ~2° earlier (onset 13° vs 15°) and faster (x_sep/c 0.50 vs 0.65 at 19°)
- Both models: gradual trailing-edge stall; no abrupt leading-edge breakdown
- Open question: SA has more separation but more lift than SST. The separation check
  uses only the wall-adjacent cells (where the flow reverses, not how thick the
  separated region is); SA's reversed region may be thinner. To check with velocity
  profiles near the TE (and with the NACA 4412's measured profiles)
- In both models the CD error starts rising at 10–11°, before separation
  → supports the adverse pressure gradient hypothesis

![Stall analysis SA](results/stall_sa.png)

### Untripped reference data (Abbott & von Doenhoff)
- Re = 6 × 10⁶, not tripped (free transition), digitised (approximate)
- CL vs α (up to post-stall); CD vs CL (drag polar, CL ≤ ~1.26 only)
- Untripped CD at CL ≈ 0: ~0.0058–0.0059, ~28% below Ladson's tripped 0.0081
  (laminar flow → lower skin friction)
- CL_max ≈ 1.60 at ~16.4°, then abrupt drop (1.09 at 17.3°)
- Reference for SST-LM (transition model), compared at equal CL for drag

### SST-LM sweep (transition model, 0–19°)
- All 15 angles completed to 6000 iterations
- CD vs Ladson (tripped): −20% at 0°, shrinking to ~0% at 11–16°: the model keeps
  laminar flow that the experiment's trip removed; at higher α the upper-surface
  transition moves close to the LE. Still ~17% below SST at 15° (likely laminar
  lower surface and a different TE boundary layer) → the near-match with Ladson at
  high α is partly a mix of effects, not proof of accuracy
- Convergence: CL std 2e-4–3e-3 from 6° upward (SST/SA ~1e-6): the transition
  point keeps moving slightly; the jagged CD error at 11–14° is partly this wobble
  → SST-LM values more uncertain than SST/SA
- Lift: 0.7–1.2% above Ladson up to 16°; CL still rising at 19° (1.695):
  transition modelling does not help with stall
- Fair test = untripped data (Abbott & von Doenhoff) at equal CL → compare_polar.py

### Comparison with untripped data (Abbott & von Doenhoff), drag at equal CL ([scripts/compare_polar.py](scripts/compare_polar.py))
| CL | SST | SA | SST-LM |
|---|---|---|---|
| ≈ 0 | +33% | +40% | +9% |
| ≈ 0.22 | +34% | +41% | +10% |
| ≈ 0.44 | +29% | +36% | +8% |
| ≈ 0.65 | +19% | +24% | +1% |
| ≈ 0.87 | +15% | +20% | +2% |
| ≈ 1.07 | +9% | +13% | −2% |
| ≈ 1.17 | +9% | +12% | −2% |

- Fully turbulent models overpredict untripped drag by 30–40% at low CL
  (laminar regions in the real flow); the gap shrinks with CL as real transition
  moves toward the LE
- SST-LM within ±2% for CL 0.65–1.17; +8–10% at low CL (transition far aft and
  sensitive; digitised data approximate)
- Lift: all models close to Abbott, slightly below at 10–11°; untripped stall
  abrupt at ~16.4° (CL ≈ 1.60), missed by all models
- Conclusion: the best model depends on the real boundary-layer state:
  turbulent → SST; laminar regions → SST-LM; near stall → none
- SST-LM converges less cleanly (CL std up to 1e-3) → noisier dataset values
- Open for race car wings: front wing in clean air may have laminar regions;
  rear wing in the car's wake likely fully turbulent

![Drag polar and untripped comparison](results/polar_models.png)

- Considered: SST-LM for drag near stall, SST elsewhere. Rejected:
  1. SST-LM's near-stall agreement with Ladson (tripped) comes from laminar
     regions absent in the experiment cancelling the shared near-stall error →
     right number for the wrong reason (cf. error cancellation in the mesh study)
  2. Switching models by angle creates an artificial jump in the dataset
     (18% drag difference at 0°) that the ML model would learn as physics
  3. No untripped drag data near stall (Abbott stops at CL ≈ 1.26) to verify it
- Principle: choose the model by the real boundary-layer state (turbulent → SST,
  laminar regions → SST-LM), consistently for the whole dataset; handle the
  near-stall drag error with a learned correction instead

### Adverse pressure gradient hypothesis ([scripts/test_apg.py](scripts/test_apg.py))
- Indicators from the upper-surface Cp: rear dCp/dx (x/c 0.5–0.95), pressure
  recovery ΔCp (suction peak → x/c 0.95), and CL/CL_max for comparison
- Excess error = CD error vs Ladson minus each model's mean error at 0–4°
  (removes SA's attached-flow friction offset)

| Indicator | r (SST) | r (SA) | r (both models) |
|---|---|---|---|
| Rear dCp/dx | 0.729 | 0.805 | 0.757 |
| Pressure recovery ΔCp | 0.953 | 0.928 | 0.934 |
| CL / CL_max | 0.938 | 0.931 | 0.927 |

- SST and SA excess errors nearly identical up to ~12° → error growth shared by
  both models (RANS property, not model-specific)
- Rear dCp/dx folds back after separation (pressure plateau in the separated
  region flattens Cp near the TE) → ambiguous, rejected in this form
- Pressure recovery and CL/CL_max equally good; indistinguishable on one airfoil
  (suction peak and lift grow together) → decisive test on the NACA 4412, where
  camber gives lift with a smaller suction peak
- Relation not linear: small up to ΔCp ≈ 6 (≤10°), steep rise ΔCp ≈ 6–10,
  plateau ΔCp > 10 (from ~14°, onset of TE separation)
- 6° bump (experimental data) lowers all correlations slightly
- Hypothesis partly supported: recovery-based indicator collapses both models;
  final test in Phase 1c

![APG test](results/apg_test.png)

## Phase 1c: NACA 4412 (cambered airfoil, trailing-edge separation)
- Reference case: NASA TMR "2D NACA 4412 Airfoil Trailing Edge Separation"
  (naca4412sep_val): M = 0.09, Re = 1.52 × 10⁶, α = 13.87°
- Experiment: Coles & Wadcock; surface Cp and velocity profiles near the TE;
  measured separation at x/c ≈ 0.85
- Chosen by NASA because the NACA 4412 has a gradual trailing-edge stall (separation
  growing with α), unlike the abrupt stall of the NACA 0012 → the type of stall
  RANS predicts; first test with measured separation location and velocity profiles
- Detailed data at one angle only → the indicator test (several angles) will need
  another data source (e.g. Abbott & von Doenhoff, NACA 4412 with roughness)

- Case 2DN44 details:
  - Geometry: NACA 4412 with the x⁴ thickness coefficient changed from
    0.1015 to 0.1036 → sharp TE at x/c = 1
  - Experiment tripped (2.5%c upper, 10.3%c lower); CFD fully turbulent
    → SST and SA are the relevant models (SST-LM not appropriate)
  - Far field at 100c (same domain shape as this project's C-grid)
  - Experimental conditions: U = 27.13 m/s, ν = 0.1605 cm²/s, c = 0.9012 m
    → Re = 1.52 × 10⁶
  - Velocity profiles traditionally compared at x/c = 0.6753, 0.7308, 0.7863,
    0.8418, 0.8973, 0.9528
  - NASA rates the case "somewhat weak": small tunnel; velocities normalised
    with a non-standard reference (CFD u/U∞ ÷ ~0.93), yet lower-surface Cp agrees
    better without correction (reason unknown) → comparisons qualitative only
  - Experimental Cp: upper-surface pressure plateau from x/c ≈ 0.75–0.8 to the
    TE → separated region

### NACA 4412 geometry ([scripts/naca4digit.py](scripts/naca4digit.py))
- General NACA 4-digit script (any code); camber line + thickness applied
  perpendicular to it; x⁴ coefficient 0.1036 (TMR: sharp TE at x = 1)
- NACA 4412: camber 0.04 at x = 0.4, thickness 0.12; TE closes exactly;
  leading point at (−0.0003, 0.0028), matching the experimental LE tap
- Check against the 51 pressure-tap coordinates: mean distance 2.4×10⁻⁴ c,
  max 1.2×10⁻³ c at x = 0.991 (lower surface near the TE): the real model used
  the original formula, with a blunt TE ~0.25% c thick → the check detects
  NASA's geometry modification itself

### General mesh script ([scripts/make_cmesh.py](scripts/make_cmesh.py))
- Same single-block C-grid as make_cmesh_naca0012.py (unchanged, cited in the
  reports), but reads any airfoil from a coordinates file
- Upper and lower surfaces distributed separately (different lengths on a
  cambered airfoil); wake and far field start at the actual TE point;
  first cell height as an option
- NACA 4412: first cell 1×10⁻⁵ m (flat-plate estimate for y⁺ = 1 at
  Re = 1.52 × 10⁶: ~1.6×10⁻⁵ m, reduced for the suction peak at 13.87°)

- NACA 4412 mesh (medium, first cell 1×10⁻⁵ m): 60,000 cells, all positive
  - Upper / lower surface lengths 1.0355 c / 1.0126 c (camber)
  - Worst neighbour size ratio 0.78; non-orthogonality max 75° (2 faces > 70°),
    avg 5.0°; skewness 0.35 (0012: 0.18) → asymmetric shape, still well within limits
  - Locating the 2 faces > 70° before running
- 4 cells with non-orthogonality > 70° located at x ≈ 1, y = 79–100c (skinny
  far-field columns above the TE; asymmetric due to camber) → harmless
- Conditions: U∞ = 31.13 m/s (M = 0.09 at T = 536 °R ≈ 298 K),
  ν = 2.048×10⁻⁵ m²/s → Re = 1.52 × 10⁶; Mach 0.09 for freestream k, ω
- Start-up: SST 0° from uniform flow → SST 13.87° from 0° → SA 13.87° from SST
- New general script [scripts/run_case.sh](scripts/run_case.sh): one case,
  both stages, optional mapFields initialisation

### NACA 4412 experimental data: what it shows
- Cp: suction peak −6.21 at the LE; lower-surface stagnation at x/c ≈ 0.028;
  upper-surface plateau Cp ≈ −0.41 from x/c ≈ 0.79 to the TE (separated region)
- CL from integrating the tap pressures ≈ 1.67 (approximate: 51 taps, pressure only)
- Velocity profiles (near-wall u/U_ref at ~0.004c off the wall):
  0.38, 0.25, 0.11, 0.02, −0.04, −0.10 at x/c = 0.675 … 0.953
  → flow reversal between 0.84 and 0.90, separation at x/c ≈ 0.86 (interpolated)
- Separated region thin and weak: reversed layer ~0.010c (x/c 0.897) and
  ~0.019c (x/c 0.953) thick, backflow ≤ 10% of U_ref
- Boundary layer roughly triples in thickness from x/c 0.68 to 0.95;
  peak −u'v' grows (0.0070 → 0.0168 U_ref²) and moves away from the wall
- Pressure plateau starts slightly before the velocity-based separation
  (~0.79 vs ~0.86): recovery stalls as the BL thickens; taps sparse there

### NACA 4412 runs (medium mesh, first cell 1×10⁻⁵ m)
| Case | CL | CD |
|---|---|---|
| SST, 0° | 0.418 | 0.0106 |
| SST, 13.87° | 1.639 | 0.0302 |
| SA, 13.87° | 1.718 | 0.0293 |
| Exp. (integrated taps, approx.) | ≈ 1.67 | – |

- CL at 0° ≈ 0.42: cambered airfoil (zero-lift angle around −4°)
- At 13.87°: SST ~2% below and SA ~3% above the approximate experimental CL;
  SA ~5% more lift than SST (same pattern as on the NACA 0012)
- SA slightly less drag than SST here (opposite of the NACA 0012)
- Comparison script: [scripts/compare_4412.py](scripts/compare_4412.py)
  (Cp, separation point, velocity and shear stress profiles; upper/lower surfaces
  split by the camber line, since the lower surface lies above y = 0 near the TE)

### NACA 4412 results (α = 13.87°, medium mesh)
- Converged (CL std 1.4e-6 SST, 5e-5 SA); y⁺ max 1.16 (SST), 1.24 (SA) ✓

| | Exp. | SST | SA |
|---|---|---|---|
| CL | ≈ 1.67 (taps) | 1.639 | 1.718 |
| CD | – | 0.03015 | 0.02929 |
| Separation x/c | ≈ 0.86 | 0.826 | 0.809 |
| Cp min | −6.21 | −7.02 | −7.42 |
| Upper Cp at x/c 0.85–0.98 | ≈ −0.41 (plateau) | ≈ −0.10 | ≈ −0.08 |

- Both models separate 3–5% chord too early; SA earlier than SST (as on the 0012)
- CFD misses the upper-surface pressure plateau: pressure keeps recovering to
  Cp ≈ −0.1 instead of stalling at −0.41 → the CFD separated region barely
  affects the pressure
- Velocity profiles: SST matches upstream of separation; SA too full near the wall.
  In the separated region both CFD boundary layers are too thin; the experiment's
  reversed layer (~1–2% c) is weak in SST and extremely thin in SA
- SA puzzle from Phase 1b explained: SA reverses only in a very thin near-wall layer
  while the rest of its BL stays fast → "earlier separation" at the wall but less
  displacement, more lift. The wall-cell separation check was misleading on its own
- Turbulent shear stress −u'v': both models ~25–50% too low, peak too close to the
  wall (SST closer to exp. than SA) → too little mixing, consistent with the thin BL
  and the missing pressure plateau
- Caveats: NASA rates the case "somewhat weak" (small tunnel; 0.93 normalisation
  uncertain → magnitudes approximate, shapes and locations robust); medium mesh only
- Nuance vs Phase 1b: on the 0012 (attached, Re 6e6) the drag suggested a TE
  boundary layer too thick; here (separated, Re 1.52e6) the measured BL is too thin
  → to revisit
- Next: compare with NASA's CFL3D SA/SST results for this case

![NACA 4412 Cp](results/naca4412_cp.png)
![NACA 4412 velocity profiles](results/naca4412_profiles_u.png)
![NACA 4412 shear stress profiles](results/naca4412_profiles_uv.png)

### Comparison with NASA's CFD (NACA 4412, 897×257 grid)
| | This CFD | NASA CFL3D | NASA FUN3D | Δ vs NASA mean |
|---|---|---|---|---|
| SA CL | 1.7176 | 1.7210 | 1.7170 | −0.1% |
| SA CD | 0.02929 | 0.02861 | 0.02947 | +0.9% |
| SST CL | 1.6390 | 1.616 | 1.615 | +1.5% |
| SST CD | 0.03015 | 0.0311 | 0.0320 | −4.4% |

- SA setup confirmed on a cambered airfoil (CL −0.1%, CD between the two codes)
- SST: +1.5% CL, −4.4% CD; consistent with the medium-mesh effect found on the
  NACA 0012 (CD ~4–5% low at high α; NASA's grid ≈ this project's fine mesh);
  NASA also notes SST does not converge readily to a steady state on this case
  (quasi-steady, small drag oscillations)
- NASA's codes give essentially the same forces with the same models → the
  discrepancies vs experiment are model limitations, not setup errors
- NASA files: Cp, velocity profiles (already ÷0.93, same lines as the experiment),
  u'v' profiles, upper-surface Cf, for SA and SST

- NASA u'v' files: uv = (u'v'/U∞²)/0.93², same lines and sign convention as the
  experiment (negative in the BL)
- NASA's own peak −u'v': SA 0.0079, SST 0.0115 vs experiment 0.0168 (last station)
  → NASA's codes also underpredict the turbulent shear stress by ~30–50%, SST closer
  than SA: same as this project's results → confirmed model limitation

### NACA 4412: this CFD vs NASA's CFD vs experiment
- SA: this CFD on top of NASA CFL3D for Cp, velocity profiles and −u'v' at all
  six stations; CL −0.1%, CD +0.9% → full pipeline (geometry, general mesh
  script, setup, post-processing) validated on a cambered airfoil with separation
- Model limitations confirmed: all four CFD results (this CFD and NASA, SA and SST)
  miss the upper-surface pressure plateau, underpredict −u'v' in the separating BL
  (peak too close to the wall) and give a too-thin BL near the TE
- SST: same Cp as NASA, but NASA's SST has ~15–25% more shear stress, extending
  further from the wall → thicker BL, velocity profiles closer to the experiment
  (almost on the data at x/c 0.68–0.84) → explains this CFD's +1.5% CL / −4.4% CD
- Candidate causes: (1) mesh (NASA ~230k cells ≈ this project's fine mesh; medium
  mesh gave ~4–5% less drag on the 0012); (2) SST variant (OpenFOAM kOmegaSST vs
  NASA's "SSTm"). SA matching NASA on the same mesh suggests SA is less
  resolution-sensitive here
- Test: SST on the NACA 4412 fine mesh
- For separating flow SST > SA in the BL; consistent with choosing SST for the dataset

![NACA 4412 Cp with NASA](results/naca4412_cp.png)
![NACA 4412 velocity profiles with NASA](results/naca4412_profiles_u.png)
![NACA 4412 shear stress with NASA](results/naca4412_profiles_uv.png)

### NACA 4412 fine mesh (SST mesh/variant test)
- Fine mesh (refine 2): 240,000 cells, first cell 5×10⁻⁶ m; worst neighbour ratio
  0.88; non-orthogonality max 64° (no faces > 70°), skewness 0.35
- SST at 13.87° initialised from the medium-mesh SST solution
- Test: fine-mesh SST moving toward NASA's SST (CL ≈ 1.616, CD ≈ 0.0316) → mesh
  effect; barely changing → SST variant
- Fine-mesh SST (13.87°): CL 1.6281 ± 0.0004, CD 0.03103 ± 0.00002; y⁺ max 0.58
- Medium → fine: CL −0.7%, CD +2.9%, toward NASA's SST
  (vs NASA mean: CL +1.5% → +0.8%, CD −4.4% → −1.6%; CD ≈ CFL3D's 0.0311)
- Remaining difference within NASA's code-to-code spread (CFL3D vs FUN3D CD ~3%)
  → the SST difference was mainly mesh resolution, not the model variant
- SST slightly unsteady on the fine mesh (CL std 4e-4 vs 1e-6 on medium),
  as NASA reports for this case on refined grids
### NACA 4412: fine-mesh SST compared
| | CL | CD | CL std | x_sep/c | Cp min | upper Cp 0.85–0.98 |
|---|---|---|---|---|---|---|
| Exp. | ≈ 1.67 | – | – | ≈ 0.86 | −6.21 | ≈ −0.41 |
| SST medium | 1.639 | 0.03015 | 1.4e-6 | 0.826 | −7.02 | −0.10 |
| SST fine | 1.628 | 0.03102 | 1.2e-4 | 0.811 | −6.95 | −0.10 |
| SA medium | 1.718 | 0.02929 | 5.0e-5 | 0.809 | −7.42 | −0.08 |

- Fine mesh: forces closer to NASA's SST (CL +0.8%, CD −1.7%), but Cp unchanged,
  velocity profiles almost unchanged, −u'v' only ~5% higher, still ~15–20% below
  NASA's SST at x/c 0.79–0.95
- Corrected conclusion: mesh explains most of the force difference vs NASA's SST,
  but not the boundary-layer difference → NASA's SST produces more turbulence in the
  separating BL than OpenFOAM's kOmegaSST (implementation/variant difference);
  in the forces this is only ~1–2%
- Separation point mesh-sensitive (0.826 → 0.811): wall-cell detection of a thin,
  weak reversed region → uncertainty ~±0.015c; judge separation from full profiles
- Comparison with experiment unchanged on both meshes and in NASA's codes: no
  pressure plateau, −u'v' too low, BL too thin near the TE → model limitations

![NACA 4412 Cp](results/naca4412_cp1.png)
![NACA 4412 velocity profiles](results/naca4412_profiles_u1.png)
![NACA 4412 shear stress](results/naca4412_profiles_uv1.png)
