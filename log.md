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
