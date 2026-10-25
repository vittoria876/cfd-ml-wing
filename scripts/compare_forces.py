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

# NASA SST codes (mean of CFL3D, FUN3D, NTS) for reference
nasa = {10: (1.0794, 0.01247), 15: (1.5092, 0.02227)}

def cfd_forces(a):
    d = root / "cases" / f"naca0012_a{a}" / "postProcessing" / "forceCoeffs1"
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

rows = []
for a in angles:
    cl, cl_sd, cd, cd_sd, it = cfd_forces(a)
    if a <= max_compare:
        cl_e = np.mean([np.interp(a, z[:, 0], z[:, 1]) for z in lad.values()])
        cd_e = np.mean([np.interp(a, z[:, 0], z[:, 2]) for z in lad.values()])
    else:
        cl_e = cd_e = np.nan
    rows.append((a, cl, cl_sd, cd, cd_sd, cl_e, cd_e, it))
r = np.array(rows)

print(f"{'alpha':>5} {'CL':>8} {'CL exp':>8} {'dCL%':>7} {'CD':>9} {'CD exp':>9} {'dCD%':>7}  last iter  CL std")
for a, cl, cl_sd, cd, cd_sd, cl_e, cd_e, it in r:
    dcl = 100 * (cl - cl_e) / cl_e if abs(cl_e) > 0.05 else np.nan
    dcd = 100 * (cd - cd_e) / cd_e
    print(f"{a:5.0f} {cl:8.4f} {cl_e:8.4f} {dcl:7.1f} {cd:9.5f} {cd_e:9.5f} {dcd:7.1f}  {it:9.0f}  {cl_sd:.1e}")

(root / "results").mkdir(exist_ok=True)
np.savetxt(root / "results" / "sweep_sst.csv", r, delimiter=",", fmt="%.6g",
           header="alpha,CL,CL_std,CD,CD_std,CL_ladson,CD_ladson,last_iter", comments="")

# ---- Plots ----
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
marks = ["s", "^", "v"]
for (name, z), m in zip(lad.items(), marks):
    ax[0].plot(z[:, 0], z[:, 1], m, mfc="none", color="k", ms=5, label=f"Ladson, {name}")
    ax[1].plot(z[:, 0], z[:, 2], m, mfc="none", color="k", ms=5, label=f"Ladson, {name}")
ax[0].plot(r[:, 0], r[:, 1], "C0o-", label="This CFD, SST (medium)")
ax[1].plot(r[:, 0], r[:, 3], "C0o-", label="This CFD, SST (medium)")
for a, (cl_n, cd_n) in nasa.items():
    ax[0].plot(a, cl_n, "C3*", ms=11, label="NASA SST codes" if a == 10 else None)
    ax[1].plot(a, cd_n, "C3*", ms=11, label="NASA SST codes" if a == 10 else None)
ax[0].set(xlabel="α [deg]", ylabel="CL", title="Lift curve")
ax[1].set(xlabel="α [deg]", ylabel="CD", title="Drag (post-stall experiment off scale)",
          ylim=(0, 0.06))

ok = ~np.isnan(r[:, 5])
lin = ok & (np.abs(r[:, 5]) > 0.05)
ax[2].plot(r[lin, 0], 100 * (r[lin, 1] - r[lin, 5]) / r[lin, 5], "C0o-", label="CL error")
ax[2].plot(r[ok, 0], 100 * (r[ok, 3] - r[ok, 6]) / r[ok, 6], "C1s-", label="CD error")
ax[2].axhline(0, color="k", lw=0.8)
ax[2].set(xlabel="α [deg]", ylabel="CFD − Ladson [%]",
          title=f"Error vs experiment (α ≤ {max_compare}°)")
for axis in ax:
    axis.grid(True, alpha=0.3)
    axis.legend(fontsize=8)
fig.tight_layout()
fig.savefig(root / "results" / "sweep_sst.png", dpi=150)
print(f"Saved: {root}/results/sweep_sst.png and sweep_sst.csv")
