import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

root = Path.home() / "cfd-ml-wing"
angles = np.array([0, 2, 4, 6, 8, 10, 11, 12, 13, 14, 15, 16, 17])
models = {"SST": ("naca0012", "C0"), "SA": ("sa", "C2")}   # fully turbulent: compare with Ladson
U_inf, window, CL_max = 52.0, 1000, 1.625
mesh = root / "cases" / "naca0012" / "constant" / "polyMesh"

def list_body(path):
    t = Path(path).read_text()
    t = t[t.index("}", t.index("FoamFile")) + 1:]
    m = re.search(r"(\d+)\s*\(", t)
    return int(m.group(1)), t[m.end():]

# ---- Mesh: upper-surface wall faces, sorted LE -> TE ----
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
up = np.where(fc[:, 1] >= 0)[0]
up = up[np.argsort(fc[up, 0])]
x_up = fc[up, 0]

def latest(case):
    times = [d for d in case.iterdir() if d.is_dir() and re.fullmatch(r"\d+", d.name)]
    return max(times, key=lambda d: int(d.name))

def pressure(path):
    t = path.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", t)
    n = int(m.group(1))
    return np.array(t[m.end():].split(None, n)[:n], float)

def cfd_forces(prefix, a):
    d = root / "cases" / f"{prefix}_a{a}" / "postProcessing" / "forceCoeffs1"
    f = d / max((p.name for p in d.iterdir()), key=float) / "coefficient.dat"
    data = np.loadtxt(f, comments="#")
    last = data[data[:, 0] > data[-1, 0] - window]
    return last[:, 4].mean(), last[:, 1].mean()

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

lad = read_zones(next((root / "references").glob("*[Ll]adson*")))
cd_exp = np.array([np.mean([np.interp(a, z[:, 0], z[:, 2]) for z in lad.values()]) for a in angles])

res = {}
for label, (prefix, _) in models.items():
    rows = []
    for k, a in enumerate(angles):
        case = root / "cases" / f"{prefix}_a{a}"
        cl, cd = cfd_forces(prefix, a)
        cp = pressure(latest(case) / "p")[cells[up]] / (0.5 * U_inf**2)
        sel = (x_up >= 0.5) & (x_up <= 0.95)
        grad = np.polyfit(x_up[sel], cp[sel], 1)[0]             # rear dCp/dx
        recovery = np.interp(0.95, x_up, cp) - cp.min()          # rise from suction peak
        err = 100 * (cd - cd_exp[k]) / cd_exp[k]
        rows.append((a, cl, cd, err, grad, recovery, cl / CL_max))
    r = np.array(rows)
    excess = r[:, 3] - r[angles <= 4, 3].mean()                 # remove the model's attached-flow offset
    res[label] = np.column_stack([r, excess])                  # col 7 = excess error

indicators = {4: "Rear dCp/dx (x/c 0.5–0.95)", 5: "Pressure recovery ΔCp", 6: "CL / CL_max"}

for label, r in res.items():
    print(f"\n=== {label} ===")
    print(f"{'alpha':>5} {'CD err%':>8} {'excess%':>8} {'dCp/dx':>8} {'recovery':>9} {'CL/CLmax':>9}")
    for row in r:
        print(f"{row[0]:5.0f} {row[3]:8.1f} {row[7]:8.1f} {row[4]:8.3f} {row[5]:9.3f} {row[6]:9.3f}")

print("\n=== Correlation of the excess CD error with each indicator (Pearson r) ===")
both = np.vstack(list(res.values()))
for col, name in indicators.items():
    rs = [np.corrcoef(r[:, col], r[:, 7])[0, 1] for r in res.values()]
    rb = np.corrcoef(both[:, col], both[:, 7])[0, 1]
    print(f"{name:30s}  SST r = {rs[0]:.3f}   SA r = {rs[1]:.3f}   both models r = {rb:.3f}")

np.savetxt(root / "results" / "apg_test.csv", both, delimiter=",", fmt="%.6g",
           header="alpha,CL,CD,CD_err,dCpdx_rear,recovery,CL_over_CLmax,excess_err",
           comments="")

fig, ax = plt.subplots(1, 3, figsize=(17, 5))
for k, (col, name) in enumerate(indicators.items()):
    for label, (_, c) in models.items():
        r = res[label]
        ax[k].plot(r[:, col], r[:, 7], "o-", color=c, ms=5, label=label)
        for row in r:
            if row[0] in (6, 10, 14):
                ax[k].annotate(f"{row[0]:.0f}°", (row[col], row[7]), fontsize=7,
                               textcoords="offset points", xytext=(4, -10), color=c)
    rb = np.corrcoef(both[:, col], both[:, 7])[0, 1]
    ax[k].set(xlabel=name, ylabel="Excess CD error vs Ladson [%]",
              title=f"{name} (both models r = {rb:.2f})")
    ax[k].grid(True, alpha=0.3)
    ax[k].legend(fontsize=8)
fig.tight_layout()
fig.savefig(root / "results" / "apg_test.png", dpi=150)
print(f"\nSaved: {root}/results/apg_test.png and apg_test.csv")
