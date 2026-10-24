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
