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
