import re
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

# Usage: python3 analyze_stall.py [prefix]   (naca0012 = SST, sa = SA, sstlm = SST-LM)
prefix = sys.argv[1] if len(sys.argv) > 1 else "naca0012"
label = {"naca0012": "SST", "sa": "SA", "sstlm": "SST-LM"}.get(prefix, prefix)

root = Path.home() / "cfd-ml-wing"
angles = [0, 2, 4, 6, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]
cp_angles = [14, 15, 16, 17, 18, 19]
U_inf = 52.0
mesh = root / "cases" / "naca0012" / "constant" / "polyMesh"

def list_body(path):
    t = Path(path).read_text()
    t = t[t.index("}", t.index("FoamFile")) + 1:]
    m = re.search(r"(\d+)\s*\(", t)
    return int(m.group(1)), t[m.end():]

# ---- Mesh (identical for all cases): airfoil faces and their wall cells ----
n, b = list_body(mesh / "points")
pts = np.array([s.split() for s in re.findall(r"\(([^()]*)\)", b)[:n]], float)
n, b = list_body(mesh / "faces")
faces = [list(map(int, s.split())) for s in re.findall(r"\d+\(([^()]*)\)", b)[:n]]
n, b = list_body(mesh / "owner")
owner = np.array(b.split(None, n)[:n], int)
m = re.search(r"airfoil\s*\{[^}]*nFaces\s+(\d+);\s*startFace\s+(\d+);",
              (mesh / "boundary").read_text())
nf, sf = int(m.group(1)), int(m.group(2))
fc = np.array([pts[faces[f]].mean(axis=0)[:2] for f in range(sf, sf + nf)])
cells = owner[sf:sf + nf]

# Upper surface, sorted from LE to TE, with its tangent direction
up = np.where(fc[:, 1] >= 0)[0]
up = up[np.argsort(fc[up, 0])]
tan = np.gradient(fc[up], axis=0)
tan /= np.linalg.norm(tan, axis=1)[:, None]

def latest(case):
    times = [d for d in case.iterdir() if d.is_dir() and re.fullmatch(r"\d+", d.name)]
    return max(times, key=lambda d: int(d.name))

def internal(path, kind):
    t = path.read_text()
    m = re.search(rf"internalField\s+nonuniform\s+List<{kind}>\s*(\d+)\s*\(", t)
    n, body = int(m.group(1)), t[m.end():]
    if kind == "scalar":
        return np.array(body.split(None, n)[:n], float)
    return np.array([s.split() for s in re.findall(r"\(([^()]*)\)", body)[:n]], float)

def drag_split(case):
    lines = [l for l in (case / "log.stage2").read_text().splitlines()
             if l.strip().startswith("Cd:")]
    return tuple(map(float, lines[-1].split()[1:4]))   # total, pressure, viscous

rows, cps = [], {}
for a in angles:
    case = root / "cases" / f"{prefix}_a{a}"
    last = latest(case)
    U = internal(last / "U", "vector")
    p = internal(last / "p", "scalar")
    cd, cd_p, cd_v = drag_split(case)

    # Near-wall velocity along the surface: negative = reversed flow (separated)
    ut = np.einsum("ij,ij->i", U[cells[up], :2], tan)
    neg = ut < 0
    if not neg.any():
        x_sep = 1.0
    elif neg[-1]:
        k = len(neg) - 1
        while k > 0 and neg[k - 1]:
            k -= 1
        x_sep = fc[up[k], 0]
    else:
        x_sep = fc[up[np.argmax(neg)], 0]
    rows.append((a, cd, cd_p, cd_v, x_sep))
    if a in cp_angles:
        cps[a] = (fc[up, 0], p[cells[up]] / (0.5 * U_inf**2))

r = np.array(rows)
print(f"=== {label} ({prefix}) ===")
print(f"{'alpha':>5} {'CD':>9} {'CD_press':>9} {'CD_visc':>9} {'press %':>8} {'x_sep/c':>8}")
for a, cd, cd_p, cd_v, xs in r:
    print(f"{a:5.0f} {cd:9.5f} {cd_p:9.5f} {cd_v:9.5f} {100*cd_p/cd:8.1f} {xs:8.3f}")
np.savetxt(root / "results" / f"stall_{prefix}.csv", r, delimiter=",", fmt="%.6g",
           header="alpha,CD,CD_pressure,CD_viscous,x_sep", comments="")

# ---- Plots ----
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
ax[0].plot(r[:, 0], r[:, 2], "C3o-", label="Pressure drag")
ax[0].plot(r[:, 0], r[:, 3], "C0s-", label="Viscous drag")
ax[0].plot(r[:, 0], r[:, 1], "k^--", ms=4, label="Total")
ax[0].set(xlabel="α [deg]", ylabel="CD", title=f"Drag split ({label}, medium mesh)")
ax[1].plot(r[:, 0], r[:, 4], "C2o-")
ax[1].set(xlabel="α [deg]", ylabel="x_sep / c",
          title=f"Separation point, upper surface ({label}; 1 = attached)", ylim=(0.5, 1.02))
cmap = plt.get_cmap("viridis")
for k, (a, (x, cp)) in enumerate(cps.items()):
    ax[2].plot(x, cp, color=cmap(k / max(1, len(cps) - 1)), label=f"α = {a}°")
ax[2].invert_yaxis()
ax[2].set(xlabel="x/c", ylabel="Cp", title=f"Upper surface Cp near stall ({label})")
for axis in ax:
    axis.grid(True, alpha=0.3)
ax[0].legend(fontsize=8)
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(root / "results" / f"stall_{prefix}.png", dpi=150)
print(f"Saved: {root}/results/stall_{prefix}.png and stall_{prefix}.csv")
