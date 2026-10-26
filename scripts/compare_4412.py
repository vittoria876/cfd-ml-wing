import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.interpolate import LinearNDInterpolator

root = Path.home() / "cfd-ml-wing"
refs = root / "references" / "naca4412"
U_inf, u_ratio, window = 31.13, 0.93, 1000     # U_ref ~ 0.93 U_inf (NASA)
cases = {"SST": ("n4412_sst_a13.87", "C0"), "SA": ("n4412_sa_a13.87", "C2")}
exp_sep, exp_cl, exp_plateau = 0.86, 1.67, -0.41

def list_body(path):
    t = Path(path).read_text()
    t = t[t.index("}", t.index("FoamFile")) + 1:]
    m = re.search(r"(\d+)\s*\(", t)
    return int(m.group(1)), t[m.end():]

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

def forces(case):
    d = case / "postProcessing" / "forceCoeffs1"
    f = d / max((p.name for p in d.iterdir()), key=float) / "coefficient.dat"
    data = np.loadtxt(f, comments="#")
    last = data[data[:, 0] > data[-1, 0] - window]
    return last[:, 4].mean(), last[:, 1].mean(), last[:, 4].std()

def read_numeric(path, ncol):
    rows = []
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        if not s or s[0].isalpha() or s[0] == "#":
            continue
        rows.append([float(v) for v in s.split()[:ncol]])
    return np.array(rows)

def read_profiles(path):
    zones, cur = {}, None
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        m = re.match(r'ZONE T="([^"]*)"', s, re.I)
        if m:
            cur = m.group(1)
            zones[cur] = []
            continue
        if cur is None or not s or s[0].isalpha() or s[0] == "#":
            continue
        zones[cur].append([float(v) for v in s.split()[:5]])
    return {k: np.array(v) for k, v in zones.items()}

# ---- Reference data and camber line ----
exp_cp = read_numeric(refs / "naca4412_cp_expt.dat", 3)
profiles = read_profiles(refs / "exp_profiles_new.dat")
geo = np.loadtxt(root / "scripts" / "naca4412.dat")
i_le = int(np.argmin(geo[:, 0]))
up_g, lo_g = geo[:i_le + 1][::-1], geo[i_le:]
def camber(x):
    return 0.5 * (np.interp(x, up_g[:, 0], up_g[:, 1]) + np.interp(x, lo_g[:, 0], lo_g[:, 1]))

res = {}
for label, (name, _) in cases.items():
    case = root / "cases" / name
    mesh = case / "constant" / "polyMesh"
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

    upper = fc[:, 1] > camber(fc[:, 0])
    up = np.where(upper)[0]
    up = up[np.argsort(fc[up, 0])]
    lo = np.where(~upper)[0]
    lo = lo[np.argsort(fc[lo, 0])]

    last = latest(case)
    p = internal(last / "p", "scalar")
    U = internal(last / "U", "vector")
    C = internal(last / "C", "vector")
    rfile = [f for f in last.iterdir() if f.name in ("R", "turbulenceProperties:R")]
    Rxy = internal(rfile[0], "symmTensor")[:, 1] if rfile else None
    cp = p[cells] / (0.5 * U_inf**2)

    # Separation: near-wall flow along the upper surface reversed up to the TE
    tan = np.gradient(fc[up], axis=0)
    tan /= np.linalg.norm(tan, axis=1)[:, None]
    neg = np.einsum("ij,ij->i", U[cells[up], :2], tan) < 0
    if not neg.any():
        x_sep = 1.0
    else:
        k = len(neg) - 1 if neg[-1] else int(np.argmax(neg))
        while neg[-1] and k > 0 and neg[k - 1]:
            k -= 1
        x_sep = fc[up[k], 0]

    # Profiles: interpolate cell-centre data onto the experimental points
    box = (C[:, 0] > 0.5) & (C[:, 0] < 1.3) & (C[:, 1] > -0.3) & (C[:, 1] < 0.5)
    vals = [U[box, 0], U[box, 1]] + ([Rxy[box]] if Rxy is not None else [])
    interp = LinearNDInterpolator(C[box, :2], np.column_stack(vals))
    prof = {}
    for zname, z in profiles.items():
        v = interp(z[:, :2])
        v[0] = 0.0                                   # point on the wall
        prof[zname] = v

    cl, cd, cl_sd = forces(case)
    sel = (fc[up, 0] > 0.85) & (fc[up, 0] < 0.98)
    res[label] = dict(cl=cl, cd=cd, cl_sd=cl_sd, x_sep=x_sep, cp_min=cp.min(),
                      plateau=cp[up][sel].mean(), up=(fc[up, 0], cp[up]),
                      lo=(fc[lo, 0], cp[lo]), prof=prof, has_R=Rxy is not None)

# ---- Table ----
print(f"{'':6} {'CL':>7} {'CD':>8} {'CL std':>8} {'x_sep/c':>8} {'Cp min':>7} {'plateau Cp':>10}")
print(f"{'Exp.':6} {exp_cl:7.3f} {'-':>8} {'-':>8} {exp_sep:8.3f} {exp_cp[:, 2].min():7.2f} {exp_plateau:10.2f}")
for label, r in res.items():
    print(f"{label:6} {r['cl']:7.3f} {r['cd']:8.5f} {r['cl_sd']:8.1e} {r['x_sep']:8.3f} "
          f"{r['cp_min']:7.2f} {r['plateau']:10.2f}")
print("(Exp. CL from integrated tap pressures and plateau Cp: approximate)")

# ---- Cp plot ----
fig, ax = plt.subplots(figsize=(8, 5.5))
ax.plot(exp_cp[:, 0], exp_cp[:, 2], "ko", mfc="none", ms=5, label="Coles & Wadcock (exp.)")
for label, (_, c) in cases.items():
    r = res[label]
    ax.plot(*r["up"], "-", color=c, lw=1.4, label=f"This CFD, {label}")
    ax.plot(*r["lo"], "-", color=c, lw=1.4)
ax.invert_yaxis()
ax.set(xlabel="x/c", ylabel="Cp", title="NACA 4412, α = 13.87°, Re = 1.52 × 10⁶")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(root / "results" / "naca4412_cp.png", dpi=150)

# ---- Velocity and shear stress profiles ----
for qty, col, scale, fname, xlab in (
        ("u", 2, u_ratio * U_inf, "naca4412_profiles_u.png", "u / U_ref"),
        ("uv", 4, (u_ratio * U_inf)**2, "naca4412_profiles_uv.png", "−u'v' / U_ref²")):
    if qty == "uv" and not all(r["has_R"] for r in res.values()):
        print("R field missing: shear stress profiles skipped")
        continue
    fig, axs = plt.subplots(1, len(profiles), figsize=(18, 5), sharey=True)
    for a, (zname, z) in zip(axs, profiles.items()):
        dist = np.hypot(z[:, 0] - z[0, 0], z[:, 1] - z[0, 1])
        sign = -1 if qty == "uv" else 1
        a.plot(sign * z[:, col], dist, "ko", mfc="none", ms=3, label="Exp.")
        for label, (_, c) in cases.items():
            v = res[label]["prof"][zname]
            cfd = v[:, 0] if qty == "u" else v[:, 2]
            a.plot(sign * cfd / scale, dist, "-", color=c, lw=1.4, label=label)
        if qty == "u":
            a.axvline(0, color="k", lw=0.6)
        a.set(title=zname, xlabel=xlab)
        a.grid(True, alpha=0.3)
    axs[0].set_ylabel("distance from the wall / c")
    axs[0].set_ylim(0, 0.15)
    axs[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(root / "results" / fname, dpi=150)

print(f"Saved: results/naca4412_cp.png, naca4412_profiles_u.png, naca4412_profiles_uv.png")
