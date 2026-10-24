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

**Solver**
- Difficult RANS cases need a two-stage run:
  1. first-order schemes + cautious relaxation to survive the start-up transient
  2. second-order schemes + SIMPLEC for accuracy and faster convergence
- Small "bounding" warnings that shrink over time are harmless; large or
  growing ones are not
- If residuals plateau but forces are stable, average the forces over the last
  part of the run and report the variation as an uncertainty

**Validation**
- Compare against the right data: tripped experiments (Ladson) for fully
  turbulent RANS
- Experimental offsets (CL ≈ −0.01 at α = 0°) are not CFD errors
- First result: CD within 4.5% of experiment at α = 0°, y⁺ < 1
