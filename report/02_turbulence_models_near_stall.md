# CFD + Machine Learning for Race Car Wings
## Part 2: Turbulence Model Errors up to Stall on the NACA 0012

---

## 1. Introduction

[Report 1](01_naca0012_validation.md) validated the CFD setup on the NACA 0012 at three angles of attack (0°, 10°, 15°): lift agreed with the experiment within 0.2–0.6%, and on a comparable mesh the drag agreed with NASA's SST reference codes within 1–2%. It also showed that the drag error against the experiment grows with angle, reaching about 18–23% at 15°, and that this is a property of the turbulence model rather than of the setup.

This report extends that analysis up to and beyond stall. Its purpose is to answer the questions that decide how the CFD data can be used to train a machine learning model:

1. Where does the CFD stop being trustworthy, and by how much?
2. Is the error a property of one turbulence model, or of steady RANS in general?
3. Does the error have a structure that a model could learn and correct?
4. Which turbulence model should generate the training data?

Three turbulence models were run over a full sweep from 0° to 19°: k-ω SST, Spalart–Allmaras, and k-ω SST with a transition model. The results are compared with tripped [1] and untripped [2] experiments and with NASA's reference codes [3, 4].

---

## 2. Method

### 2.1 Turbulence models

| Model | OpenFOAM name | Transported turbulence quantities | Freestream values |
|---|---|---|---|
| k-ω SST [5] | `kOmegaSST` | k, ω | k∞ = 1.08 × 10⁻³ m²/s², ω∞ = 1.39 × 10⁴ s⁻¹ (νt/ν = 0.009), as in Report 1 |
| Spalart–Allmaras (SA) [6] | `SpalartAllmaras` | ν̃ | ν̃∞ = 3ν, the convention used for NASA's CFL3D runs [4] |
| SST with transition (SST-LM) [7] | `kOmegaSSTLM` | k, ω, γ (intermittency), Re_θt | k and ω as SST; γ∞ = 1; Re_θt∞ ≈ 1225 from the Langtry–Menter correlation at Tu ≈ 0.052% |

SST and SA assume a turbulent boundary layer everywhere. SST-LM can predict laminar regions and their transition to turbulence.

### 2.2 Simulations

- **Mesh and setup:** the validated medium single-block C-grid (60,000 cells) and boundary conditions of Report 1.
- **Angles:** 0°, 2°, 4°, 6°, 8°, 10°–19° in 1° steps (15 angles per model, 45 runs).
- **Initialisation:** the SST runs were chained in increasing angle, each initialised from the converged solution at the previous angle (as in a wind tunnel sweep). The SA and SST-LM runs were initialised from the converged SST solution at the same angle.
- **Solution strategy:** first-order stage (500 iterations), then second-order schemes with SIMPLEC up to iteration 6000 (or until the residual targets were met).
- **Averaging:** forces averaged over the last 1,000 iterations; the standard deviation of CL over that window is used as a convergence measure.

### 2.3 Comparison with experiment

- **Tripped data (Ladson [1]):** the reference for SST and SA, which assume a turbulent boundary layer. The three grit-size data sets are interpolated to the CFD angles and averaged. The interpolation is not done across the experiment's stall jump (between about 17.1° and 18.2°), so the quantitative comparison stops at 17°.
- **Untripped data (Abbott & von Doenhoff [2]):** the reference for SST-LM. The drag is given against CL, so it is compared at equal CL, which limits the comparison to CL ≤ 1.26 (about 11.5°). The data are digitised from a book plot and approximate.

### 2.4 Post-processing

- **Drag split:** pressure and viscous contributions, from OpenFOAM's force output.
- **Separation point:** the first position on the upper surface, moving from the leading edge, from which the velocity in the wall-adjacent cells points upstream all the way to the trailing edge.
- **Error indicators:** computed from the upper-surface Cp (Section 3.6).

---

## 3. Results

### 3.1 Consistency with NASA's reference codes

| | This CFD (SST) | NASA SST (3 codes) | Δ | This CFD (SA) | NASA SA (7 codes) | Δ |
|---|---|---|---|---|---|---|
| CL 10° | 1.0656 | 1.0794 | −1.3% | 1.0738 | 1.0935 | −1.8% |
| CL 15° | 1.4972 | 1.5092 | −0.8% | 1.5250 | 1.5518 | −1.7% |
| CD 0° | 0.00786 | 0.00809 | −2.8% | 0.00828 | 0.00817 | +1.4% |
| CD 10° | 0.01213 | 0.01247 | −2.7% | 0.01269 | 0.01236 | +2.7% |
| CD 15° | 0.02110 | 0.02227 | −5.3% | 0.02163 | 0.02127 | +1.7% |

Both models agree with NASA's codes within the expected differences: about 1.1% lower lift from incompressibility (NASA's codes are compressible at M = 0.15), and a few percent in drag from the medium mesh (Report 1). The SA setup is therefore consistent with the reference implementations.

### 3.2 Forces over the full sweep

| α | CL SST | CL SA | CL SST-LM | CL Ladson | CD SST | CD SA | CD SST-LM | CD Ladson |
|---|---|---|---|---|---|---|---|---|
| 0° | 0.0000 | 0.0000 | 0.0000 | −0.0088 | 0.00786 | 0.00828 | 0.00642 | 0.00808 |
| 2° | 0.2186 | 0.2207 | 0.2217 | 0.2118 | 0.00799 | 0.00843 | 0.00657 | 0.00817 |
| 4° | 0.4366 | 0.4401 | 0.4422 | 0.4283 | 0.00843 | 0.00888 | 0.00704 | 0.00838 |
| 6° | 0.6522 | 0.6568 | 0.6563 | 0.6462 | 0.00921 | 0.00968 | 0.00787 | 0.00858 |
| 8° | 0.8627 | 0.8689 | 0.8662 | 0.8589 | 0.01040 | 0.01090 | 0.00928 | 0.00999 |
| 10° | 1.0656 | 1.0738 | 1.0711 | 1.0628 | 0.01213 | 0.01269 | 0.01099 | 0.01169 |
| 11° | 1.1619 | 1.1724 | 1.1684 | 1.1598 | 0.01331 | 0.01385 | 0.01210 | 0.01234 |
| 12° | 1.2548 | 1.2678 | 1.2635 | 1.2546 | 0.01471 | 0.01525 | 0.01339 | 0.01297 |
| 13° | 1.3438 | 1.3592 | 1.3544 | 1.3423 | 0.01640 | 0.01694 | 0.01488 | 0.01416 |
| 14° | 1.4250 | 1.4454 | 1.4346 | 1.4253 | 0.01849 | 0.01902 | 0.01546 | 0.01562 |
| 15° | 1.4972 | 1.5250 | 1.5178 | 1.5004 | 0.02110 | 0.02163 | 0.01746 | 0.01792 |
| 16° | 1.5602 | 1.5954 | 1.5843 | 1.5649 | 0.02453 | 0.02504 | 0.02055 | 0.02085 |
| 17° | 1.6050 | 1.6515 | 1.6558 | 1.6150 | 0.02937 | 0.02977 | 0.02329 | 0.02464 |
| 18° | 1.6304 | 1.6803 | 1.6908 | post-stall | 0.03630 | 0.03719 | 0.02875 | post-stall |
| 19° | 1.6228 | 1.6439 | 1.6950 | post-stall | 0.04740 | 0.05217 | 0.03721 | post-stall |

![Lift, drag and error vs experiment for the three models](../results/sweep_models.png)
*Figure 1: Lift curve, drag and error against Ladson's tripped data for SST, SA and SST-LM, with NASA's reference results at 10° and 15°.*

**Lift.** SST predicts lift within ±0.6% of the experiment from 6° to 17°, including the maximum (CL ≈ 1.63). SA is consistently above the experiment, increasingly with angle (+1.0% at 10° to +2.3% at 17°), and overshoots the maximum (1.68 against about 1.62). SST-LM lies between them up to 16°. The larger percentage errors at 2°–4° are mostly a constant offset of about 0.008, matching Ladson's offset at 0° (CL = −0.0088, attributed to model or tunnel asymmetry).

**Stall.** In both experiments the lift collapses abruptly: from about 1.62 to 1.0–1.2 between 17° and 18° (tripped), and from 1.60 to 1.09 between 16.4° and 17.3° (untripped). **No model predicts this.** From 18° to 19°, SST loses 0.5% of its lift and SA 2.2%, while SST-LM is still rising (1.695 at 19°). Above stall, the models overpredict lift by roughly 40–60% and underpredict drag by a factor of 5–10.

### 3.3 Drag error structure (fully turbulent models)

| α | 0° | 2° | 4° | 6° | 8° | 10° | 11° | 12° | 13° | 14° | 15° | 16° | 17° |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ΔCD SST | −2.7% | −2.2% | +0.7% | +7.3% | +4.2% | +3.8% | +7.9% | +13.4% | +15.8% | +18.4% | +17.7% | +17.6% | +19.2% |
| ΔCD SA | +2.5% | +3.2% | +6.0% | +12.8% | +9.2% | +8.5% | +12.2% | +17.6% | +19.6% | +21.7% | +20.7% | +20.1% | +20.9% |

The drag error has the same structure in both models, in three regimes:

1. **0°–10°:** small and scattered. Ladson's three data sets themselves differ by up to about ±4% here, and the bump at 6° appears in both models, which points to the experimental data rather than the CFD.
2. **10°–14°:** a steep rise, from about 4% to 18% (SST).
3. **14°–17°:** a plateau at about 18–21%.

SA is shifted up by about 3–5 percentage points at every angle (Section 3.4). Since the medium mesh underpredicts SST drag at high angles by about 4–5% (Report 1), the error of the SST model itself at 14°–17° is closer to 23%, consistent with NASA's codes.

### 3.4 Drag split and separation

| α | CD viscous SST | CD viscous SA | CD pressure SST | CD pressure SA | x_sep/c SST | x_sep/c SA |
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

![Drag split, separation point and Cp near stall, SST](../results/stall_sst.png)
*Figure 2: SST: drag split, separation point on the upper surface, and upper-surface Cp from 14° to 19°.*

![Drag split, separation point and Cp near stall, SA](../results/stall_sa.png)
*Figure 3: Same for Spalart–Allmaras.*

- **Viscous drag is nearly constant**, even slowly decreasing, as the upper-surface boundary layer thickens under the adverse pressure gradient. **Pressure drag grows about tenfold** and dominates above 10°. The extra drag predicted near stall is therefore pressure drag, linked to the boundary layer displacement near the trailing edge.
- **SA's constant offset is skin friction:** its viscous drag at 0° is 5.7% higher than SST's, while the pressure drag is nearly equal.
- **Both models predict a gradual trailing-edge stall:** separation starts at the trailing edge (about 15° for SST, 13° for SA) and creeps forward, while the leading-edge suction peak keeps growing (Cp ≈ −14 at 19°). The abrupt lift collapse of the experiments is typical of a stall initiated near the leading edge, which neither model reproduces.
- **The drag error starts growing at 10°–11°, before any separation** in either model. Most of the error therefore comes from the attached boundary layer near the trailing edge becoming too thick, not from separation itself.
- **Open question:** SA separates earlier than SST, yet produces more lift. The separation check uses only the wall-adjacent cells, so it detects where the flow reverses but not how thick the reversed region is; SA's separated region may be thinner. This can be checked with velocity profiles, and with the measured profiles of the NACA 4412 case.

Note that the separation locations are CFD predictions only: Ladson measured forces, not separation.

### 3.5 Transition model against untripped data

| CL | ΔCD SST | ΔCD SA | ΔCD SST-LM |
|---|---|---|---|
| ≈ 0 | +33% | +40% | +9% |
| ≈ 0.22 | +34% | +41% | +10% |
| ≈ 0.44 | +29% | +36% | +8% |
| ≈ 0.65 | +19% | +24% | +1% |
| ≈ 0.87 | +15% | +20% | +2% |
| ≈ 1.07 | +9% | +13% | −2% |
| ≈ 1.17 | +9% | +12% | −2% |

*Drag compared with Abbott & von Doenhoff [2] (untripped) at equal CL.*

![Drag polar and comparison with untripped data](../results/polar_models.png)
*Figure 4: Lift curve and drag polar against untripped (Abbott & von Doenhoff) and tripped (Ladson) data, and drag error against the untripped data at equal CL.*

- **Fully turbulent models overpredict untripped drag by 30%–40% at low CL**, because the real boundary layer is laminar over a large part of the airfoil. The gap shrinks with CL, as the real transition point moves toward the leading edge.
- **SST-LM is within ±2% from CL ≈ 0.65 to 1.17**, and 8–10% high at low CL, where transition lies far aft and is most sensitive to the freestream conditions (and where the digitised reference is least certain).
- **SST-LM converges less cleanly:** the CL standard deviation over the averaging window is 2 × 10⁻⁴ to 3 × 10⁻³ from 6° upward, against about 10⁻⁶ for SST and SA, as the predicted transition point keeps moving slightly between iterations.
- Against the tripped data, SST-LM's drag near stall happens to be close to Ladson's (within −1% to −5% at 14°–17°). This is not physical agreement: the model keeps laminar regions that the trip strip removed in the experiment, which offsets the shared near-stall error. Using SST-LM near stall and SST elsewhere was therefore rejected: it would give the right number for the wrong reason, introduce an artificial jump in the dataset at the switching angle, and could not be verified, since no untripped drag data exist near stall.

### 3.6 What drives the drag error?

Three indicators were computed from the upper-surface Cp of each SST and SA case:

- **Rear pressure gradient:** slope of Cp over x/c = 0.5–0.95
- **Pressure recovery ΔCp:** rise in Cp from the suction peak to x/c = 0.95
- **CL / CL_max**, with CL_max = 1.625 from the experiment

To compare the two models, each model's mean error at 0°–4° (its attached-flow offset) is subtracted, leaving the **excess error** that develops near stall.

| Indicator | r (SST) | r (SA) | r (both models) |
|---|---|---|---|
| Rear dCp/dx | 0.729 | 0.805 | 0.757 |
| Pressure recovery ΔCp | 0.953 | 0.928 | 0.934 |
| CL / CL_max | 0.938 | 0.931 | 0.927 |

*Pearson correlation of the excess drag error with each indicator, 0°–17°.*

![Excess drag error against the three indicators](../results/apg_test.png)
*Figure 5: Excess drag error (vs Ladson) against the three indicators, for SST and SA.*

- **The two models collapse onto the same curve** up to about 12°, confirming that the growth of the error is shared by both models.
- **The rear pressure gradient fails once separation starts:** the pressure becomes nearly constant in the separated region, which flattens the Cp curve near the trailing edge, so the gradient decreases again at 15°–17° while the error stays high.
- **Pressure recovery and CL/CL_max correlate equally well** (r ≈ 0.93). On a symmetric airfoil the suction peak and the lift grow together, so the two cannot be distinguished here.
- **The relation is not linear:** small up to ΔCp ≈ 6 (≤ 10°), a steep rise for ΔCp ≈ 6–10, and a plateau beyond ΔCp ≈ 10, coinciding with the onset of trailing-edge separation.

The hypothesis that the drag error is driven by the adverse pressure gradient on the rear upper surface is therefore partly supported. The decisive test is a cambered airfoil, where camber produces lift with a smaller suction peak, so that pressure recovery and CL/CL_max diverge.

---

## 4. Discussion

**A limitation of steady RANS, not of one model.** All three models miss the stall in the same way: a gradual trailing-edge stall instead of an abrupt collapse. Two independent fully turbulent models also share the same drag error structure. This is consistent with the literature, where the poor prediction of separation under adverse pressure gradients by RANS models has motivated machine-learning corrections of the turbulence model itself, for example by Singh et al. [8].

**The right model depends on the real boundary-layer state.** For a turbulent boundary layer (tripped, rough surface, or a wing in a turbulent wake), SST gives the best results. Where laminar regions exist, SST-LM captures the much lower drag. Near and beyond stall, none of the models is reliable.

**Limitations of this study:**

| Limitation | Effect |
|---|---|
| Single airfoil (symmetric) | Indicators cannot be distinguished; transfer to other geometries untested |
| Medium mesh | Drag ~4–5% low at high α for SST (Report 1); mesh effect on SA and SST-LM not quantified |
| Experimental data | Ladson's scatter ±4% at low α, 6° bump; Abbott data digitised and approximate, drag only up to CL ≈ 1.26 |
| Angle interpolation | No comparison across the stall jump (above 17°) |
| Separation check | Detects where the near-wall flow reverses, not the thickness of the separated region |
| Convergence near stall | SST runs at 16°–19° stopped on residuals with forces still varying (CL std ~10⁻³); SST-LM wobbles from 6° upward |
| Steady solver | The real flow near and beyond stall is likely unsteady |

---

## 5. Implications for the Machine Learning Model

| Quantity | Behaviour of the RANS error | Strategy |
|---|---|---|
| CL before stall | Small (SST ±0.6%) | Use the RANS data as is |
| CD in attached flow, boundary-layer state | Dominated by laminar vs turbulent assumption | Choose the model by the real boundary-layer state, consistently for the whole dataset |
| CD approaching stall | Smooth, systematic, shared by models, correlated with pressure recovery / CL/CL_max | Learned correction (multi-fidelity) based on a physical indicator |
| CL and CD at and beyond stall | Qualitatively wrong (no abrupt collapse) | Flag high uncertainty; higher-fidelity data where needed |

SST remains the choice for generating the dataset for fully turbulent conditions, with the turbulence model recorded as part of the data, so that the model's assumptions travel with it.

---

## 6. Conclusions and Next Steps

1. **Lift before stall** is predicted very well by SST (±0.6%); SA and SST-LM are 1–2.5% high.
2. **Stall is not predicted by any steady RANS model** tested, with or without transition.
3. **The drag error has a systematic structure:** dominated by the boundary-layer state at low angles, then a shared rise from about 10° to 14° that begins before separation and plateaus near stall.
4. **The extra drag is pressure drag**, linked to the boundary layer near the trailing edge.
5. **A pressure-recovery indicator collapses both models' errors onto one curve**, but cannot yet be distinguished from CL/CL_max.
6. **The turbulence model must match the real boundary-layer state**, and should not be switched with angle.

**Next:** the NACA 4412 (Phase 1c), with measured separation location and velocity profiles, to test whether these error trends and the pressure-recovery indicator transfer to a cambered airfoil, and to address the open question on SA's separated region.

---

## 7. Reproducibility

| Script | Purpose |
|---|---|
| [scripts/setup_case_models.py](../scripts/setup_case_models.py) | Case setup with `--model SST / SA / SSTLM` |
| [scripts/run_sweep.sh](../scripts/run_sweep.sh) | SST angle sweep, each angle from the previous one |
| [scripts/run_model.sh](../scripts/run_model.sh) | SA / SST-LM runs, initialised from the SST case at the same angle |
| [scripts/compare_models.py](../scripts/compare_models.py) | Forces and error vs Ladson for all models (Figure 1) |
| [scripts/analyze_stall.py](../scripts/analyze_stall.py) | Drag split, separation point, Cp near stall (Figures 2, 3) |
| [scripts/compare_polar.py](../scripts/compare_polar.py) | Drag polar and comparison with untripped data (Figure 4) |
| [scripts/test_apg.py](../scripts/test_apg.py) | Error indicator test (Figure 5) |

Data: [results/sweep_models.csv](../results/sweep_models.csv), [results/polar_models.csv](../results/polar_models.csv), [results/apg_test.csv](../results/apg_test.csv). Software: OpenFOAM v2512, Python 3 (NumPy, Matplotlib).

---

## References

[1] Ladson, C. L., "Effects of Independent Variation of Mach and Reynolds Numbers on the Low-Speed Aerodynamic Characteristics of the NACA 0012 Airfoil Section," NASA TM 4074, October 1988, [https://ntrs.nasa.gov/citations/19880019495](https://ntrs.nasa.gov/citations/19880019495).

[2] Abbott, I. H., and von Doenhoff, A. E., *Theory of Wing Sections*, Dover Publications, New York, 1959.

[3] NASA Langley Research Center, Turbulence Modeling Resource, "2DN00: 2D NACA 0012 Airfoil Validation Case," SST results, [https://tmbwg.github.io/turbmodels/naca0012_val_sst.html](https://tmbwg.github.io/turbmodels/naca0012_val_sst.html).

[4] NASA Langley Research Center, Turbulence Modeling Resource, "2DN00: 2D NACA 0012 Airfoil Validation Case," SA results, [https://tmbwg.github.io/turbmodels/naca0012_val_sa.html](https://tmbwg.github.io/turbmodels/naca0012_val_sa.html).

[5] Menter, F. R., "Two-Equation Eddy-Viscosity Turbulence Models for Engineering Applications," *AIAA Journal*, Vol. 32, No. 8, 1994, pp. 1598–1605.

[6] Spalart, P. R., and Allmaras, S. R., "A One-Equation Turbulence Model for Aerodynamic Flows," AIAA Paper 92-0439, 1992.

[7] Langtry, R. B., and Menter, F. R., "Correlation-Based Transition Modeling for Unstructured Parallelized Computational Fluid Dynamics Codes," *AIAA Journal*, Vol. 47, No. 12, 2009, pp. 2894–2906.

[8] Singh, A. P., Medida, S., and Duraisamy, K., "Machine-Learning-Augmented Predictive Modeling of Turbulent Separated Flows over Airfoils," *AIAA Journal*, Vol. 55, No. 7, 2017, pp. 2215–2227.
