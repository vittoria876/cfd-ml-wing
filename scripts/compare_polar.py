import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

root = Path.home() / "cfd-ml-wing"
refs = root / "references"
angles = [0, 2, 4, 6, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]
window = 1000
models = {"SST": ("naca0012", "C0"), "SA": ("sa", "C2"), "SST-LM": ("sstlm", "C4")}

def cfd_forces(prefix, a):
    d = root / "cases" / f"{prefix}_a{a}" / "postProcessing" / "forceCoeffs1"
    f = d / max((p.name for p in d.iterdir()), key=float) / "coefficient.dat"
    data = np.loadtxt(f, comments="#")
    last = data[data[:, 0] > data[-1, 0] - window]
    return last[:, 4].mean(), last[:, 1].mean(), last[:, 4].std(), last[:, 1].std()

def read_columns(path):
    """Plain two-column file (comments '#', one 'variables=' line)."""
    rows = []
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        if not s or s[0] in "#vV":
            continue
        try:
            rows.append([float(v) for v in s.split()[:2]])
        except ValueError:
            pass
    return np.array(rows)

def read_zones(path):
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

ab_cl = read_columns(refs / "0012_abbottdata_cl.dat")              # alpha, CL
ab_cd = read_columns(refs / "0012_abbottdata_cd.dat")              # CL, CD
ab_cd = ab_cd[np.argsort(ab_cd[:, 0])]
lad = read_zones(next(refs.glob("*[Ll]adson*")))                   # alpha, CL, CD

res = {m: np.array([cfd_forces(p, a) for a in angles]) for m, (p, _) in models.items()}

# ---- Drag vs Abbott (untripped) at equal CL ----
cl_max_ab = ab_cd[:, 0].max()
for m, r in res.items():
    print(f"\n=== {m} vs Abbott & von Doenhoff (untripped), CD at equal CL ===")
    print(f"{'alpha':>5} {'CL':>8} {'CD':>9} {'CD Abbott':>10} {'dCD%':>7}  CL std")
    for k, a in enumerate(angles):
        cl, cd, cl_sd, _ = r[k]
        if cl <= cl_max_ab:
            cd_ab = np.interp(cl, ab_cd[:, 0], ab_cd[:, 1])
            print(f"{a:5.0f} {cl:8.4f} {cd:9.5f} {cd_ab:10.5f} {100*(cd-cd_ab)/cd_ab:7.1f}  {cl_sd:.1e}")
        else:
            print(f"{a:5.0f} {cl:8.4f} {cd:9.5f} {'(beyond data)':>10}          {cl_sd:.1e}")

# ---- CSV ----
cols, header = [np.array(angles)], ["alpha"]
for m, r in res.items():
    cols += [r[:, 0], r[:, 1], r[:, 2], r[:, 3]]
    header += [f"CL_{m}", f"CD_{m}", f"CL_std_{m}", f"CD_std_{m}"]
np.savetxt(root / "results" / "polar_models.csv", np.column_stack(cols), delimiter=",",
           fmt="%.6g", header=",".join(header), comments="")

# ---- Plots ----
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
pos = ab_cl[:, 0] >= 0
ax[0].plot(ab_cl[pos, 0], ab_cl[pos, 1], "D", color="C3", mfc="none", ms=6,
           label="Abbott & von Doenhoff (untripped)")
ax[1].plot(ab_cd[:, 0], ab_cd[:, 1], "D", color="C3", mfc="none", ms=6,
           label="Abbott & von Doenhoff (untripped)")
first = True
for z in lad.values():
    ax[0].plot(z[:, 0], z[:, 1], "s", color="0.5", mfc="none", ms=4,
               label="Ladson (tripped)" if first else None)
    ax[1].plot(z[:, 1], z[:, 2], "s", color="0.5", mfc="none", ms=4,
               label="Ladson (tripped)" if first else None)
    first = False
for m, (p, c) in models.items():
    r = res[m]
    ax[0].plot(angles, r[:, 0], "o-", color=c, ms=4, label=f"This CFD, {m}")
    ax[1].plot(r[:, 0], r[:, 1], "o-", color=c, ms=4, label=f"This CFD, {m}")
    ok = r[:, 0] <= cl_max_ab
    cd_ab = np.interp(r[ok, 0], ab_cd[:, 0], ab_cd[:, 1])
    ax[2].plot(r[ok, 0], 100 * (r[ok, 1] - cd_ab) / cd_ab, "s-", color=c, ms=4, label=m)
ax[0].set(xlabel="α [deg]", ylabel="CL", title="Lift curve", xlim=(-0.5, 20))
ax[1].set(xlabel="CL", ylabel="CD", title="Drag polar", xlim=(-0.1, 1.8), ylim=(0, 0.04))
ax[2].axhline(0, color="k", lw=0.8)
ax[2].set(xlabel="CL", ylabel="CFD − Abbott [%]",
          title="Drag error vs untripped data (equal CL)")
for axis in ax:
    axis.grid(True, alpha=0.3)
    axis.legend(fontsize=7)
fig.tight_layout()
fig.savefig(root / "results" / "polar_models.png", dpi=150)
print(f"\nSaved: {root}/results/polar_models.png and polar_models.csv")
