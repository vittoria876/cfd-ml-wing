import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

root = Path.home() / "cfd-ml-wing"
angles = [0, 2, 4, 6, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]
window = 1000           # average over the last 1000 iterations of each run
max_compare = 17        # no interpolation of the experiment across its stall jump

# Models to compare: label -> case name prefix (add "SST-LM": "sstlm" later)
models = {"SST": "naca0012", "SA": "sa"}
colors = {"SST": "C0", "SA": "C2", "SST-LM": "C4"}
# NASA reference codes (means): SST of 3 codes, SA of 7 codes
nasa = {"SST": {10: (1.0794, 0.01247), 15: (1.5092, 0.02227)},
        "SA":  {10: (1.0935, 0.01236), 15: (1.5518, 0.02127)}}

def cfd_forces(prefix, a):
    d = root / "cases" / f"{prefix}_a{a}" / "postProcessing" / "forceCoeffs1"
    f = d / max((p.name for p in d.iterdir()), key=float) / "coefficient.dat"
    data = np.loadtxt(f, comments="#")
    last = data[data[:, 0] > data[-1, 0] - window]
    return (last[:, 4].mean(), last[:, 4].std(),
            last[:, 1].mean(), last[:, 1].std(), int(data[-1, 0]))

def read_zones(path):
    """Tecplot-style file -> {zone title: array of (alpha, CL, CD)}."""
    zones, cur = {}, None
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        m = re.match(r'zone.*t\s*=\s*"([^"]*)"', s, re.I)
        if m:
            cur = m.group(1)
            zones[cur] = []
            continue
        if cur is None or not s or s[0] in "#vV":
            continue
        try:
            zones[cur].append([float(v) for v in s.split()[:3]])
        except ValueError:
            pass
    return {k: np.array(v) for k, v in zones.items() if v}

lad = read_zones(next((root / "references").glob("*[Ll]adson*")))
cl_exp = np.array([np.mean([np.interp(a, z[:, 0], z[:, 1]) for z in lad.values()])
                   if a <= max_compare else np.nan for a in angles])
cd_exp = np.array([np.mean([np.interp(a, z[:, 0], z[:, 2]) for z in lad.values()])
                   if a <= max_compare else np.nan for a in angles])

res = {}
for label, prefix in models.items():
    res[label] = np.array([cfd_forces(prefix, a) for a in angles])  # CL, CL_std, CD, CD_std, iter

# ---- Tables ----
for label, r in res.items():
    print(f"\n=== {label} ===")
    print(f"{'alpha':>5} {'CL':>8} {'CL exp':>8} {'dCL%':>7} {'CD':>9} {'CD exp':>9} {'dCD%':>7}  last iter  CL std")
    for k, a in enumerate(angles):
        cl, cl_sd, cd, cd_sd, it = r[k]
        dcl = 100 * (cl - cl_exp[k]) / cl_exp[k] if abs(cl_exp[k]) > 0.05 else np.nan
        dcd = 100 * (cd - cd_exp[k]) / cd_exp[k]
        print(f"{a:5.0f} {cl:8.4f} {cl_exp[k]:8.4f} {dcl:7.1f} {cd:9.5f} {cd_exp[k]:9.5f} {dcd:7.1f}  {it:9.0f}  {cl_sd:.1e}")

# ---- CSV: one row per angle, columns per model ----
cols = [np.array(angles)]
header = ["alpha"]
for label, r in res.items():
    cols += [r[:, 0], r[:, 1], r[:, 2], r[:, 3]]
    header += [f"CL_{label}", f"CL_std_{label}", f"CD_{label}", f"CD_std_{label}"]
cols += [cl_exp, cd_exp]
header += ["CL_ladson", "CD_ladson"]
(root / "results").mkdir(exist_ok=True)
np.savetxt(root / "results" / "sweep_models.csv", np.column_stack(cols), delimiter=",",
           fmt="%.6g", header=",".join(header), comments="")

# ---- Plots ----
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
for (name, z), m in zip(lad.items(), ["s", "^", "v"]):
    ax[0].plot(z[:, 0], z[:, 1], m, mfc="none", color="k", ms=5, label=f"Ladson, {name}")
    ax[1].plot(z[:, 0], z[:, 2], m, mfc="none", color="k", ms=5, label=f"Ladson, {name}")
ok = ~np.isnan(cl_exp)
lin = ok & (np.abs(cl_exp) > 0.05)
A = np.array(angles)
for label, r in res.items():
    c = colors[label]
    ax[0].plot(A, r[:, 0], "o-", color=c, ms=4, label=f"This CFD, {label}")
    ax[1].plot(A, r[:, 2], "o-", color=c, ms=4, label=f"This CFD, {label}")
    for a, (cl_n, cd_n) in nasa.get(label, {}).items():
        ax[0].plot(a, cl_n, "*", color=c, mec="k", ms=12,
                   label=f"NASA {label} codes" if a == 10 else None)
        ax[1].plot(a, cd_n, "*", color=c, mec="k", ms=12,
                   label=f"NASA {label} codes" if a == 10 else None)
    ax[2].plot(A[lin], 100 * (r[lin, 0] - cl_exp[lin]) / cl_exp[lin], "o-", color=c,
               ms=4, label=f"CL error, {label}")
    ax[2].plot(A[ok], 100 * (r[ok, 2] - cd_exp[ok]) / cd_exp[ok], "s--", color=c,
               ms=4, label=f"CD error, {label}")
ax[0].set(xlabel="α [deg]", ylabel="CL", title="Lift curve")
ax[1].set(xlabel="α [deg]", ylabel="CD", title="Drag (post-stall experiment off scale)",
          ylim=(0, 0.06))
ax[2].axhline(0, color="k", lw=0.8)
ax[2].set(xlabel="α [deg]", ylabel="CFD − Ladson [%]",
          title=f"Error vs experiment (α ≤ {max_compare}°)")
for axis in ax:
    axis.grid(True, alpha=0.3)
    axis.legend(fontsize=7)
fig.tight_layout()
fig.savefig(root / "results" / "sweep_models.png", dpi=150)
print(f"\nSaved: {root}/results/sweep_models.png and sweep_models.csv")
