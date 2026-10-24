import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

root = Path.home() / "cfd-ml-wing"
out = root / "results"
out.mkdir(exist_ok=True)

def read_zones(path):
    """Read a Tecplot-style file into {alpha: array of (x, Cp)}."""
    zones, cur = {}, None
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        m = re.match(r'zone.*alpha\s*=\s*([-\d.]+)', s, re.I)
        if m:
            cur = float(m.group(1))
            zones[cur] = []
            continue
        if cur is None or not s or s[0] in "#vV":
            continue
        try:
            zones[cur].append([float(v) for v in s.split()[:2]])
        except ValueError:
            pass
    return {a: np.array(v) for a, v in zones.items()}

def read_cfd(case):
    """Return upper and lower surface (x, Cp), each sorted by x."""
    d = np.loadtxt(root / "cases" / case / "cp_surface.csv", delimiter=",", skiprows=1)
    up, lo = d[d[:, 1] >= 0], d[d[:, 1] < 0]
    return up[np.argsort(up[:, 0])], lo[np.argsort(lo[:, 0])]

greg = read_zones(root / "references" / "CP_Gregory_expdata.dat")
cfl3d = read_zones(root / "references" / "n0012cp_cfl3d_sst.dat")

fig_all, axes = plt.subplots(1, 3, figsize=(16, 5))
for k, a in enumerate((0, 10, 15)):
    fig, ax = plt.subplots(figsize=(7, 5))
    for axis in (ax, axes[k]):
        c = cfl3d[float(a)]
        axis.plot(c[:, 0], c[:, 1], "k-", lw=0.8, label="CFL3D SST (NASA, 897×257)")
        for case, style, lab in ((f"naca0012_a{a}", "C0-", "This CFD, medium (60k)"),
                                 (f"fine_a{a}", "C3--", "This CFD, fine (240k)")):
            up, lo = read_cfd(case)
            axis.plot(up[:, 0], up[:, 2], style, lw=1.4, label=lab)
            axis.plot(lo[:, 0], lo[:, 2], style, lw=1.4)
        g = greg[float(a)]
        axis.plot(g[:, 0], g[:, 1], "ko", mfc="none", ms=5,
                  label="Gregory & O'Reilly (exp., Re = 2.88M, upper)")
        axis.invert_yaxis()
        axis.set_xlabel("x/c")
        axis.set_ylabel("Cp")
        axis.set_title(f"NACA 0012, α = {a}°")
        axis.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(out / f"cp_alpha{a}.png", dpi=150)
    plt.close(fig)

axes[0].legend(fontsize=7, loc="lower right")
fig_all.tight_layout()
fig_all.savefig(out / "cp_all.png", dpi=150)
print(f"Saved: {out}/cp_alpha0.png, cp_alpha10.png, cp_alpha15.png, cp_all.png")
