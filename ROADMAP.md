# Project Roadmap

ML surrogate model for race car wing aerodynamics, from a validated CFD setup
to an interactive tool for multi-element wings in ground effect.

## Phase 0: Setup ✅
- [x] WSL2 Ubuntu, OpenFOAM v2512, ParaView, gmsh, Python
- [x] GitHub repository, project log, lessons learned
- [x] First tutorial run (airFoil2D) with Bernoulli sanity check

## Phase 1: CFD validation on the NACA 0012 ✅
- [x] Test case and reference data (NASA TMR 2DN00, Ladson, Gregory & O'Reilly)
- [x] Geometry script (TMR NACA 0012)
- [x] First cell height estimate (y⁺ ≈ 1)
- [x] Single-block C-grid mesh script (native OpenFOAM format)
- [x] Case setup script (k-ω SST, two-stage solution strategy)
- [x] Forces at α = 0°, 10°, 15° vs experiment
- [x] Comparison with NASA SST reference codes
- [x] Mesh independence study (coarse / medium / fine)
- [x] Cp distributions vs experiment and CFL3D
- [x] Validation report ([report](report/))

## Phase 1b: Turbulence model error study up to stall (NACA 0012)
- [x] Angle sweep 0–19° (steps of 1–2°), each angle initialised from the previous one
      ([run_sweep.sh](scripts/run_sweep.sh))
- [x] Comparison script: CL, CD and error vs Ladson ([compare_forces.py](scripts/compare_forces.py))
- Turbulence models:
  - [x] k-ω SST: CL, CD, convergence behaviour, error vs Ladson
  - [x] Spalart–Allmaras
  - [x] k-ω SST with transition (kOmegaSSTLM)
- [x] Compare CL_max and the angle of stall with the experiment (SST)
- [x] Split drag into pressure and viscous parts vs α
- [x] Flow fields near stall (16–19°): separation location and growth
- [x] Cp distributions near stall
- [x] Look for correlations of the error with physical indicators
      (first result for SST: CD error vs CL/CL_max)
- [x] Test the adverse pressure gradient hypothesis (CD error vs rear upper-surface dCp/dx)
- [x] Test whether the error trends transfer to another geometry (→ Phase 1c, NACA 4412)
- [x] Report: limits of RANS near stall and basis for the multi-fidelity correction

## Phase 1c: Cambered airfoil with trailing-edge separation (NACA 4412)
- [x] Test case and reference data from NASA TMR (NACA 4412 trailing-edge separation case):
      conditions, measured Cp, velocity profiles and separation location
- [x] Geometry script for the NACA 4412 (cambered, non-symmetric)
- [x] Generalise the C-grid mesh script to any airfoil coordinates
- [x] Mesh quality checks (cellVolumeRatio, non-orthogonality) and y⁺ verification
- [x] Simulations with the turbulence models from Phase 1b
- [x] Compare CL, CD, Cp and separation location with experiment and NASA's reference codes
- [x] Mesh independence check (at least medium vs fine)
- [x] Check whether the error trends from the NACA 0012 transfer to this geometry
- [x] Validation report

## Phase 1d: Drag error across airfoils (indicator test)
- [ ] Digitise NACA 4412 polar with standard roughness (Abbott & von Doenhoff,
      Re = 6 × 10⁶) with WebPlotDigitizer; note the digitising uncertainty
- [ ] SST angle sweep on the NACA 4412 (medium mesh)
- [ ] Test pressure recovery vs CL/CL_max as drag-error indicator on two airfoils
- [ ] If promising: 2–3 more NACA airfoils from the same source (e.g. 0015/4415, 23012)
- [ ] Independent check: S809 (NREL data, different design family)
- [ ] Report

## Phase 2: Inverted wing in ground effect
- [ ] Select reference experiment (Zerihan & Zhang, single element)
- [ ] Adapt geometry and mesh script (inverted airfoil, ground plane, ride height)
- [ ] Moving ground boundary condition
- [ ] Validate downforce and Cp at several ride heights
- [ ] Check Reynolds number effects (race car wings: Re ≈ 10⁶ or lower)
- [ ] Validation report

## Phase 3: Automated dataset (single element)
- [ ] Geometry parametrisation (camber, thickness, angle, ride height)
- [ ] Fully automated pipeline: parameters → mesh → run → CL, CD, Cp
- [ ] Automatic convergence and quality checks for every run
- [ ] Sampling strategy (Latin Hypercube + denser near stall)
- [ ] Generate the first dataset

## Phase 4: First ML surrogate
- [ ] Baseline model for CL and CD
- [ ] Cp prediction along the surface
- [ ] Uncertainty estimation (Gaussian process or ensemble)
- [ ] Active learning loop: new CFD runs where the model is most uncertain
- [ ] Accuracy assessment vs held-out CFD cases
- [ ] Report

## Phase 5: Multi-element wing (main plane + flap)
- [ ] Validate a two-element configuration in ground effect (Zerihan & Zhang)
- [ ] Mesh approach for multiple elements
- [ ] Parametrisation (gap, overlap, flap angle, element shapes)
- [ ] Multi-element dataset
- [ ] Extend the ML model to multi-element wings
- [ ] Report

## Phase 6: Near-stall accuracy
- [ ] Higher-fidelity data near stall (selected cases)
- [ ] Multi-fidelity model (many RANS + few high-fidelity points)
- [ ] Assess stall prediction (CL_max, angle of stall) against reference data

## Phase 7: Tool
- [ ] Python package with a clean API: `predict(geometry, alpha, ride_height)`
- [ ] Optimisation example (e.g. maximum downforce at a drag limit)
- [ ] Streamlit web app: sliders, wing drawing, Cp plot, forces
- [ ] Show the valid range and uncertainty; warn outside the training data
- [ ] Final summary report and README
