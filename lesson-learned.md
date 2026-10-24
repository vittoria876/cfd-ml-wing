# Lessons learned

## Phase 1: NACA 0012 validation (Oct 2026)
*Toolchain setup, meshing and first validated result (α = 0°)*

**Workflow**
- Validate before building on anything: the ML model will learn whatever the
  CFD says, including its errors
- Script everything (geometry, mesh, case setup): every fix becomes permanent,
  and the same scripts will generate the ML dataset
- When something fails, locate the problem before changing things
  (e.g. write every iteration and find the blow-up in ParaView)

**Meshing**
- For 2D structured meshes in OpenFOAM, blockMesh is more robust than
  gmsh + gmshToFoam: no conversion step to break
- checkMesh checks cells individually; it does NOT catch size jumps between
  neighbors. Check cell-size ratios across block interfaces, especially at the
  far field, not just near the airfoil
- Size the first cell from a y⁺ estimate (flat-plate correlation), then verify
  with the yPlus utility after the run
- Visualise mesh quality fields before any run:
  `checkMesh -writeFields '(cellVolumeRatio nonOrthoAngle skewness)'`, then
  colour by cellVolumeRatio in ParaView (1 = equal neighbours). It would have
  caught both of my block-layout mistakes before any simulation
- A mesh that converges at one angle of attack can still fail at another:
  inclined flow crosses the grid differently (α = 0° converged, α = 10° diverged
  on the same mesh)
- In multi-block meshes, cell sizes can't be matched between a block that fans
  out (around the LE) and a strip-like block (over the rear surface). For airfoil
  C-grids, use a single structured block, which is what NASA's grids do
- Building the mesh directly in the solver's own format removes conversion
  problems entirely, and lets the script check quality before writing
- In extremely flat cells (aspect ratio > 10⁴), even a tiny height variation
  between neighbouring columns creates huge non-orthogonality. Keep row heights
  constant along very stretched regions (like the wake cut)
- ParaView's Threshold filter + the Information tab (bounds, cell count)
  locate bad cells precisely, even when they're too thin to see

**Solver**
- Difficult RANS cases need a two-stage run:
  1. first-order schemes + cautious relaxation to survive the start-up transient
  2. second-order schemes + SIMPLEC for accuracy and faster convergence
- Small "bounding" warnings that shrink over time are harmless; large or
  growing ones are not
- If residuals plateau but forces are stable, average the forces over the last
  part of the run and report the variation as an uncertainty
- The initial field affects the path to convergence, not the converged answer
  (for flows with a single steady state). Initialising a new angle from a
  converged neighbouring angle (`mapFields`) avoids violent start-up transients.
  Near stall, multiple steady states can exist: approach high angles from below,
  like the experiment
- With `runTimeModifiable true`, OpenFOAM re-reads settings files during a run:
  changing endTime/schemes while a run is still going changes that run.
  Never start the next stage until the previous one is confirmed Done
  (check `jobs`), or chain the stages in one command with `&&`

**Validation**
- Compare against the right data: tripped experiments (Ladson) for fully
  turbulent RANS
- Experimental offsets (CL ≈ −0.01 at α = 0°) are not CFD errors
- First result: CD within 4.5% of experiment at α = 0°, y⁺ < 1
- Compare against other CFD codes with the same turbulence model, not only
  experiments: it separates model limitations (shared by all codes) from
  setup errors (only yours). Here, the +18% drag at 15° turned out to be the
  SST model itself
- Account for compressibility when comparing an incompressible solver with
  compressible reference results, even at low Mach (≈1% in lift at M = 0.15)
- Good agreement with experiment can hide cancelling errors: the medium mesh
  matched Ladson's drag better than the fine mesh, because its discretisation
  error partly offset the turbulence model's error. A mesh study is what
  reveals this
- Lift converges with mesh refinement much faster than drag; drag depends on
  near-wall gradients and needs the finer mesh
- A compromised coarse level (high y⁺, skewed cells) breaks Richardson
  extrapolation; ensure all levels have comparable quality, or use the
  medium–fine difference as the uncertainty
- Pressure distributions converge with the mesh faster than drag: Cp was
  identical on the medium and fine meshes while drag still changed ~4%
- Where two independent CFD codes agree with each other but not with the
  experiment, look at the experiment's conditions first (Reynolds number,
  data quality)
