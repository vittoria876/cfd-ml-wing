# CFD + Machine Learning for Race Car Wings
## Part 3: Trailing-Edge Separation on the NACA 4412

---

## 1. Introduction

[Report 2](02_turbulence_models_near_stall.md) showed that steady RANS turbulence models predict lift well before stall but miss the stall itself, and that their drag error near stall has a systematic structure. That study relied on integrated forces only, so the mechanism behind the errors could only be inferred.

This report uses a case where the flow itself was measured: the NACA 4412 at maximum lift, from the NASA Turbulence Modeling Resource (case 2DN44) [1], based on the experiments of Coles and Wadcock [2, 3]. The experiment provides the surface pressure, velocity profiles through the boundary layer near the trailing edge, and the turbulent shear stress, at a condition with trailing-edge separation.

The case serves three purposes:

1. **Generality of the pipeline:** the first cambered airfoil, requiring a general geometry script and a mesh generator that works for any airfoil.
2. **Inside the boundary layer:** comparing velocity and turbulent shear stress profiles, and the separation location, rather than forces alone.
3. **Separating model limitations from setup errors:** comparing with NASA's own CFD results for the same case and turbulence models.

---

## 2. Test Case and Reference Data

### 2.1 Conditions

| Parameter | Value |
|---|---|
| Airfoil | NACA 4412, NASA TMR definition: x⁴ thickness coefficient 0.1036 instead of 0.1015, closing the trailing edge sharply at x/c = 1 |
| Mach number | 0.09 |
| Reynolds number | 1.52 × 10⁶ (chord-based) |
| Angle of attack | 13.87° (near maximum lift) |
| Boundary layer | Tripped in the experiment (2.5% chord upper, 10.3% chord lower surface) → fully turbulent CFD |

The NACA 4412 was chosen by NASA because it stalls gradually from the trailing edge, with a separated region that grows with angle of attack [3], rather than abruptly from the leading edge like the NACA 0012. This is the type of stall that RANS models predict (Report 2), so the models are tested on favourable ground.

### 2.2 Reference data

| Source | Content |
|---|---|
| Coles & Wadcock (experiment) [2, 3] | Surface Cp (51 taps); velocity (u, v) and turbulent shear stress (u'v') profiles at x/c = 0.6753, 0.7308, 0.7863, 0.8418, 0.8973, 0.9528, along lines roughly normal to the surface |
| NASA CFL3D, SA and SST [1] | Cp, velocity and u'v' profiles along the same lines; CL and CD from CFL3D and FUN3D on a 897 × 257 grid |

**Limitations of the experiment, as stated by NASA [1]:** the wind tunnel was small, and the measured velocities were normalised with a reference velocity about one chord below and behind the airfoil, so that CFD velocities must be divided by about 0.93 (and u'v' by 0.93²) to compare. The lower-surface Cp nevertheless agrees better without this correction, for unknown reasons. NASA therefore rates the case "somewhat weak", and comparisons should be viewed qualitatively: shapes, trends and locations are reliable, exact magnitudes less so.

### 2.3 What the experiment shows

- **Pressure:** suction peak Cp = −6.21 at the leading edge; stagnation point on the lower surface at x/c ≈ 0.028; on the upper surface, the pressure stops recovering and forms a **plateau at Cp ≈ −0.41** from x/c ≈ 0.79 to the trailing edge, the signature of separated flow.
- **Lift:** integrating the tap pressures gives CL ≈ 1.67 (approximate: 51 taps, pressure only).
- **Separation:** the near-wall velocity decreases along the surface (u/U_ref = 0.38, 0.25, 0.11, 0.02 at the first four stations) and reverses at the last two (−0.04, −0.10). Interpolating gives **separation at x/c ≈ 0.86**, consistent with the literature [3].
- **The separated region is thin and weak:** the reversed-flow layer is about 0.010c thick at x/c = 0.897 and 0.019c at 0.953, with backflow of at most 10% of U_ref.
- **The boundary layer roughly triples in thickness** from x/c = 0.68 to 0.95, and the **peak turbulent shear stress grows** (−u'v' from 0.0070 to 0.0168 U_ref²) **and moves away from the wall** (from about 0.012c to 0.056c).

---

## 3. Method

### 3.1 Geometry

A general NACA 4-digit script ([naca4digit.py](../scripts/naca4digit.py)) builds the camber line and adds the thickness perpendicular to it [4], for any 4-digit code and x⁴ coefficient.

![NACA 4412 geometry with the pressure tap locations](../scripts/naca4412.png)
*Figure 1: NACA 4412 (TMR definition), camber line, and the 51 pressure tap locations of the experiment.*

The geometry was checked against the 51 pressure tap coordinates of the experiment: mean distance 2.4 × 10⁻⁴ c, maximum 1.2 × 10⁻³ c at x/c = 0.991 on the lower surface. The maximum is explained by the geometry modification itself: the wind tunnel model used the original formula, which leaves a blunt trailing edge about 0.25% of the chord thick.

### 3.2 Mesh

The single-block C-grid of Report 1 was generalised to any airfoil ([make_cmesh.py](../scripts/make_cmesh.py)): it reads a coordinate file, distributes points separately on the upper and lower surfaces (1.0355c and 1.0126c long on the NACA 4412), and starts the wake and far field at the actual trailing edge.

| | Medium | Fine |
|---|---|---|
| Cells | 60,000 | 240,000 |
| First cell height | 1.0 × 10⁻⁵ m | 5.0 × 10⁻⁶ m |
| Worst neighbour size ratio | 0.78 | 0.88 |
| Max / average non-orthogonality | 75° (4 far-field cells > 70°) / 5.0° | 64° / 4.7° |
| Max skewness | 0.35 | 0.35 |

The first cell height was chosen from a flat-plate estimate for y⁺ = 1 at Re = 1.52 × 10⁶ (about 1.6 × 10⁻⁵ m), reduced to allow for the leading-edge suction peak. The few highly non-orthogonal cells of the medium mesh lie 80–100 chords from the airfoil, in uniform flow.

### 3.3 Simulations

- **Flow inputs:** U∞ = 31.13 m/s (M = 0.09 at the reference temperature of 536 °R), ν = 2.048 × 10⁻⁵ m²/s, freestream turbulence as in Reports 1 and 2.
- **Models:** k-ω SST [5] and Spalart–Allmaras [6], fully turbulent, as for the tripped experiment.
- **Runs:** SST at 0° from uniform flow, then SST at 13.87° initialised from it, then SA at 13.87° initialised from the SST solution; finally SST on the fine mesh, initialised from the medium-mesh solution. Each run: first-order stage, then second-order schemes with SIMPLEC to iteration 6000 ([run_case.sh](../scripts/run_case.sh)).
- **Convergence:** CL standard deviation over the final iterations: 1.4 × 10⁻⁶ (SST medium), 5 × 10⁻⁵ (SA), 1–4 × 10⁻⁴ (SST fine; NASA also reports that SST does not converge readily to a steady state on refined grids for this case [1]).
- **Near-wall resolution:** y⁺ max = 1.16 (SST medium), 1.24 (SA), 0.58 (SST fine).

### 3.4 Post-processing ([compare_4412.py](../scripts/compare_4412.py))

- **Upper and lower surfaces** are separated by the camber line, since near the trailing edge the NACA 4412 lower surface lies above y = 0.
- **Velocity and shear stress profiles** are interpolated from the CFD cell centres onto exactly the experimental measurement points, and normalised with 0.93 U∞ as specified by NASA. The CFD shear stress comes from the modelled Reynolds stresses.
- **Separation point:** the first location on the upper surface from which the velocity in the wall-adjacent cells is reversed up to the trailing edge.

---

## 4. Results

### 4.1 Forces

| | CL | CD | Δ CL vs NASA | Δ CD vs NASA |
|---|---|---|---|---|
| Experiment (integrated taps, approx.) | ≈ 1.67 | – | – | – |
| **SA**, this CFD (medium) | 1.7176 | 0.02929 | −0.1% | +0.9% |
| SA, NASA CFL3D / FUN3D | 1.7210 / 1.7170 | 0.02861 / 0.02947 | | |
| **SST**, this CFD (medium) | 1.6390 | 0.03015 | +1.5% | −4.4% |
| **SST**, this CFD (fine) | 1.6281 | 0.03103 | +0.8% | −1.7% |
| SST, NASA CFL3D / FUN3D | 1.616 / 1.615 | 0.0311 / 0.0320 | | |

- **SA reproduces NASA's two codes almost exactly.**
- **SST on the medium mesh differs by +1.5% in lift and −4.4% in drag**; on the fine mesh, comparable in size to NASA's grid, the difference drops to +0.8% and −1.7%, within the spread between NASA's own codes (about 3% in drag). The fine-mesh drag (0.0310) is practically equal to CFL3D's (0.0311).
- As on the NACA 0012, **SA predicts more lift than SST** (here by about 5%). The approximate experimental lift lies between the two.

### 4.2 Pressure distribution

![Cp comparison](../results/naca4412_cp.png)
*Figure 2: Surface pressure: experiment, this CFD (SA, SST medium and fine) and NASA CFL3D (dashed).*

All CFD results, including NASA's, are practically identical to each other, and share the same differences from the experiment:

- **The upper-surface pressure plateau is missing:** the CFD pressure keeps recovering to Cp ≈ −0.10 between x/c = 0.85 and 0.98, instead of stalling at −0.41.
- **Slightly less suction over most of the upper surface** (x/c ≈ 0.1–0.7).
- **A higher suction peak** (Cp ≈ −7.0 for SST, −7.4 for SA, against −6.21 measured), partly because the single tap at the nose may not capture the true peak just behind it.

### 4.3 Separation

| | Experiment | SST medium | SST fine | SA medium |
|---|---|---|---|---|
| Separation x/c | ≈ 0.86 | 0.826 | 0.811 | 0.809 |

Both models predict the near-wall flow reversing 3–5% of the chord too early, SA earlier than SST, as on the NACA 0012. The separation point moves by about 0.015c between the medium and fine meshes: detecting a thin, weak reversed-flow region from the wall-adjacent cells is resolution-sensitive, so the full velocity profiles are a more reliable measure.

### 4.4 Velocity profiles

![Velocity profiles](../results/naca4412_profiles_u.png)
*Figure 3: Velocity profiles at the six stations: experiment, this CFD and NASA CFL3D (dashed).*

- **Upstream of separation (x/c = 0.675–0.786):** SST agrees well with the experiment; SA is too full near the wall.
- **In the separated region (x/c = 0.84–0.95):** all CFD boundary layers are too thin, reaching the outer velocity closer to the wall (about 0.08c against 0.10c at x/c = 0.95), and the reversed-flow region is weaker than measured. SST shows a weak, thin reversed layer; SA reverses only in an extremely thin layer at the wall, with fast flow just above it.
- **This CFD's SA is on top of NASA's SA at every station.** NASA's SST boundary layer is somewhat thicker than this CFD's SST and closer to the experiment; refining the mesh moves this CFD's SST only slightly toward it.

### 4.5 Turbulent shear stress

![Shear stress profiles](../results/naca4412_profiles_uv.png)
*Figure 4: Turbulent shear stress −u'v' at the six stations: experiment, this CFD and NASA CFL3D (dashed).*

- **All CFD results underpredict the turbulent shear stress** in the separating boundary layer, by about 25–50%, and place its peak too close to the wall. At the last station, the experiment reaches −u'v' ≈ 0.0168 U_ref², against about 0.0115 for NASA's SST, 0.0105 for this CFD's SST on the fine mesh, and 0.008 for both SA results.
- **SST is closer to the experiment than SA**, in both this CFD and NASA's.
- **NASA's SST produces about 15–20% more shear stress than this CFD's SST at x/c = 0.79–0.95, on both meshes.** The fine mesh increases this CFD's values by only about 5%.

---

## 5. Discussion

### 5.1 One mechanism behind the discrepancies

The comparisons tell a consistent story. In the experiment, the boundary layer approaching the trailing edge becomes strongly turbulent, with the turbulence spreading away from the wall; it thickens rapidly, separates, and the separated region displaces the outer flow enough to stop the pressure recovery (the plateau). In all the RANS results:

**too little turbulent shear stress → boundary layer too thin → separated region too weak to displace the outer flow → no pressure plateau.**

Since NASA's independent codes show exactly the same behaviour with the same turbulence models, these are **limitations of the SA and SST models**, not of this setup.

### 5.2 The SA puzzle from Report 2

On the NACA 0012, SA appeared to separate earlier than SST yet produced more lift. The velocity profiles explain it: SA reverses the flow only in an extremely thin layer next to the wall, while the rest of its boundary layer stays fast. It therefore "separates" earlier by the wall-cell criterion, but displaces the outer flow least of all the models, and keeps more lift. **Where the near-wall flow reverses matters less than how thick and strong the separated region is.**

### 5.3 SST implementation and mesh

The medium-mesh difference between this CFD's SST and NASA's is mainly a **mesh effect for the forces**: the fine mesh brings lift and drag within NASA's code-to-code spread. It is **not a mesh effect for the boundary-layer turbulence**: NASA's SST produces more shear stress on comparable meshes, pointing to differences between SST implementations or variants (NASA labels its results "SSTm"). In this case, these differences change the forces by only about 1–2%, but they are visible in the boundary layer, exactly where the models are most sensitive.

### 5.4 Revisiting the hypothesis of Report 2

On the NACA 0012, the drag error appeared before separation, which suggested that the attached boundary layer near the trailing edge was **too thick** in the CFD. Here, with direct measurements, the separating boundary layer is **too thin**. The two cases differ (attached vs separated flow, Re = 6 × 10⁶ vs 1.52 × 10⁶), and the NACA 0012 conclusion was indirect, so the results are not necessarily contradictory; but the earlier explanation should be treated as unconfirmed.

The pressure-recovery indicator of Report 2 could not be tested here, since detailed data exist at one angle only.

### 5.5 Limitations

| Limitation | Effect |
|---|---|
| Experiment rated "somewhat weak" by NASA | Small tunnel, normalisation uncertainty: magnitudes approximate, shapes and locations reliable |
| Experimental CL from 51 taps | Approximate (pressure only) |
| One angle of attack | No angle trends; indicator test not possible |
| Separation detection | Wall-cell criterion sensitive to near-wall resolution (~±0.015c) |
| SST slightly unsteady on the fine mesh | CL std ~10⁻⁴, as reported by NASA |

---

## 6. Implications for the Machine Learning Model

- **The pipeline generalises:** geometry, meshing, setup and post-processing work for a cambered airfoil and reproduce NASA's reference code (SA) at the level of velocity and shear stress profiles.
- **Forces can look right while the flow is wrong:** lift is within a few percent of the experiment, yet the boundary layer, the separated region and the pressure recovery near the trailing edge are not. For race car wings near maximum downforce, where separation on the suction side limits performance, the RANS training data will carry the same bias: too little turbulent mixing and an over-optimistic pressure recovery.
- **SST remains the model of choice** for separating flow, but its results depend somewhat on the implementation: the training data should record the solver and model variant used.
- **Validation of a surrogate should include pressure distributions and, where possible, flow details**, not only integrated forces.

---

## 7. Conclusions and Next Steps

1. The pipeline was generalised to any airfoil and validated on the NACA 4412: SA reproduces NASA's CFL3D essentially exactly (CL −0.1%, CD +0.9%, identical Cp and profiles).
2. With a comparable mesh, SST agrees with NASA's SST forces within their code-to-code spread; NASA's SST produces 15–20% more boundary-layer shear stress, an implementation difference.
3. All RANS results, including NASA's, miss the measured pressure plateau and underpredict the turbulent shear stress in the separating boundary layer by about 25–50%, leaving it too thin: a confirmed limitation of the turbulence models.
4. Both models predict separation 3–5% of the chord too early; SA reverses only in a very thin near-wall layer, which explains its higher lift despite earlier separation.
5. SST is closer to the experiment than SA inside the boundary layer.

**Open items:** the pressure-recovery indicator test (requires multi-angle data for a second airfoil, e.g. NACA 4412 data with leading-edge roughness [4]); the boundary-layer-thickness explanation of Report 2.

**Next phase:** the inverted wing in ground effect.

---

## 8. Reproducibility

| Script | Purpose |
|---|---|
| [scripts/naca4digit.py](../scripts/naca4digit.py) | NACA 4-digit geometry, with check against measured surface points |
| [scripts/make_cmesh.py](../scripts/make_cmesh.py) | Single-block C-grid for any airfoil (`--airfoil`, `--first-cell`, `--refine`) |
| [scripts/setup_case_models.py](../scripts/setup_case_models.py) | Case setup (`--model`, `--U`, `--nu`, `--mach`, `--mesh`, `--name`) |
| [scripts/run_case.sh](../scripts/run_case.sh) | One case, both stages, optional initialisation from another case |
| [scripts/compare_4412.py](../scripts/compare_4412.py) | Forces, Cp, separation, velocity and shear stress profiles vs experiment and NASA (Figures 2–4) |

Reference data: [references/naca4412/](../references/naca4412/). Software: OpenFOAM v2512, Python 3 (NumPy, SciPy, Matplotlib).

---

## References

[1] NASA Langley Research Center, Turbulence Modeling Resource, "2DN44: 2D NACA 4412 Airfoil Trailing Edge Separation," [https://tmbwg.github.io/turbmodels/naca4412sep_val.html](https://tmbwg.github.io/turbmodels/naca4412sep_val.html).

[2] Coles, D., and Wadcock, A. J., "Flying-Hot-Wire Study of Flow Past an NACA 4412 Airfoil at Maximum Lift," *AIAA Journal*, Vol. 17, No. 4, 1979, pp. 321–329, [https://doi.org/10.2514/3.61127](https://doi.org/10.2514/3.61127).

[3] Wadcock, A. J., "Structure of the Turbulent Separated Flow Around a Stalled Airfoil," NASA CR-152263, February 1979, [https://ntrs.nasa.gov/citations/19790012839](https://ntrs.nasa.gov/citations/19790012839).

[4] Abbott, I. H., and von Doenhoff, A. E., *Theory of Wing Sections*, Dover Publications, New York, 1959.

[5] Menter, F. R., "Two-Equation Eddy-Viscosity Turbulence Models for Engineering Applications," *AIAA Journal*, Vol. 32, No. 8, 1994, pp. 1598–1605.

[6] Spalart, P. R., and Allmaras, S. R., "A One-Equation Turbulence Model for Aerodynamic Flows," AIAA Paper 92-0439, 1992.
