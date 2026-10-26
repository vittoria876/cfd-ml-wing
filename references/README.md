# Reference data

External data used to validate the CFD setup. All files are unmodified copies
of the originals, downloaded from the NASA Turbulence Modeling Resource (TMR),
case 2DN00: [2D NACA 0012 Airfoil Validation](https://tmbwg.github.io/turbmodels/naca0012_val.html).

## Files

| File | Content | Source | Conditions |
|---|---|---|---|
| `[Ladson force data file]` | CL and CD vs angle of attack | Experiment: Ladson, NASA TM 4074 (1988) | Re = 6 × 10⁶, M = 0.15, transition tripped (80, 120 and 180 grit) |
| `CP_Gregory_expdata.dat` | Cp vs x/c, upper surface only, at α = 0°, 10°, 15° | Experiment: Gregory & O'Reilly, ARC R&M 3726 (1970) | Re = 2.88 × 10⁶, tripped; digitised from a photocopy (approximate) |
| `n0012cp_cfl3d_sst.dat` | Cp vs x, both surfaces, at α = 0°, 10°, 15° | CFD: NASA CFL3D, SST model | 897 × 257 grid, Re = 6 × 10⁶, M = 0.15 |
| `n0012clcd_cfl3d_sst.dat` | CL and CD vs angle of attack | CFD: NASA CFL3D, SST model | 897 × 257 grid, Re = 6 × 10⁶, M = 0.15 |
| `[NASA airfoil points file]` | NACA 0012 surface coordinates (TMR definition) | NASA TMR | Sharp trailing edge at x/c = 1 |
| `0012_abbottdata_cl.dat` | CL vs angle of attack | Experiment: Abbott & von Doenhoff, *Theory of Wing Sections* | Re = 6 × 10⁶, **not tripped** (free transition); digitised, approximate |
| `0012_abbottdata_cd.dat` | CD vs **CL** (drag polar), CL up to ≈ 1.26 | Experiment: Abbott & von Doenhoff, *Theory of Wing Sections* | Re = 6 × 10⁶, **not tripped**; digitised, approximate |

## File format

All `.dat` files use the Tecplot text format:
- lines starting with `#` are comments (source, conditions, notes)
- `variables=` names the columns
- each `zone, t="..."` line starts a new block of data (one per angle of attack,
  or one per grit size for Ladson's data)
- each data line holds the values of the columns, separated by spaces

## Notes for use

- **Ladson** is the primary reference for forces. It is tripped and at the same
  Reynolds number as the CFD, so it suits fully turbulent RANS simulations.
  The three grit sizes are independent repeats of the experiment; their spread
  indicates the measurement uncertainty.
- **Ladson's angles are not exact round values** (e.g. 10.10°–10.18° instead of
  10°). Interpolate or correct to the CFD angles before comparing.
- **Ladson's CL at α ≈ 0° is about −0.01**: an experimental offset
  (model/tunnel asymmetry), not a physical effect. A symmetric airfoil gives
  CL = 0 in CFD.
- **Gregory & O'Reilly** is at a lower Reynolds number (2.88 × 10⁶) and was
  digitised from a photocopy: use it for the shape of the pressure distribution,
  not for small differences.
- **CFL3D** results are compressible (M = 0.15), use a point-vortex farfield
  correction, and have high numerical error very close to the trailing edge
  (see the file header). They are a reference for what the SST model predicts,
  not for the true flow.
  - **Abbott & von Doenhoff** is untripped: compare it with transition-model results
  (SST-LM), not with fully turbulent RANS. Its CD is given against CL (drag polar),
  so compare at the same CL, not at the same angle. Untripped CD at CL ≈ 0 is
  ≈ 0.0058–0.0059, ~28% below Ladson's tripped 0.0081 (laminar flow, lower friction)

## References

1. Ladson, C. L., "Effects of Independent Variation of Mach and Reynolds Numbers
   on the Low-Speed Aerodynamic Characteristics of the NACA 0012 Airfoil Section,"
   NASA TM 4074, October 1988, [https://ntrs.nasa.gov/citations/19880019495](https://ntrs.nasa.gov/citations/19880019495).
2. Gregory, N., and O'Reilly, C. L., "Low-Speed Aerodynamic Characteristics of
   NACA 0012 Aerofoil Sections, including the Effects of Upper-Surface Roughness
   Simulating Hoar Frost," Aeronautical Research Council R&M 3726, January 1970.
3. NASA Langley Research Center, Turbulence Modeling Resource, "2DN00: 2D NACA 0012
   Airfoil Validation Case," [https://tmbwg.github.io/turbmodels/naca0012_val.html](https://tmbwg.github.io/turbmodels/naca0012_val.html).
