import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

ap = argparse.ArgumentParser(description="NACA 4-digit airfoil coordinates")
ap.add_argument("--code", default="4412", help="NACA 4-digit code, e.g. 4412")
ap.add_argument("--te-coeff", type=float, default=0.1036,
                help="x^4 thickness coefficient (0.1015 = original, 0.1036 = sharp TE at x = 1)")
ap.add_argument("--n", type=int, default=200, help="points per surface")
ap.add_argument("--check", default=None, help="file with x, y of measured surface points")
args = ap.parse_args()

m = int(args.code[0]) / 100      # maximum camber
p = int(args.code[1]) / 10       # position of maximum camber
t = int(args.code[2:]) / 100     # thickness
name = f"naca{args.code}"

# Cosine spacing: points clustered at LE and TE
x = 0.5 * (1 - np.cos(np.linspace(0, np.pi, args.n)))

# Thickness distribution (with the chosen x^4 coefficient)
yt = 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2
              + 0.2843 * x**3 - args.te_coeff * x**4)

# Camber line and its slope
if m == 0:
    yc = np.zeros_like(x)
    dyc = np.zeros_like(x)
else:
    front = x < p
    yc = np.where(front, m / p**2 * (2 * p * x - x**2),
                  m / (1 - p)**2 * ((1 - 2 * p) + 2 * p * x - x**2))
    dyc = np.where(front, 2 * m / p**2 * (p - x), 2 * m / (1 - p)**2 * (p - x))
th = np.arctan(dyc)

# Thickness applied perpendicular to the camber line
xu, yu = x - yt * np.sin(th), yc + yt * np.cos(th)
xl, yl = x + yt * np.sin(th), yc - yt * np.cos(th)

# One loop: TE -> upper -> LE -> lower -> TE (same order as naca0012_tmr.dat)
X = np.concatenate([xu[::-1], xl[1:]])
Y = np.concatenate([yu[::-1], yl[1:]])
out = f"{name}.dat"
np.savetxt(out, np.column_stack([X, Y]), fmt="%.10f",
           header=f"NACA {args.code}, x^4 coefficient {args.te_coeff}, columns: x y")

print(f"NACA {args.code}: max camber {m:.2f} at x = {p:.1f}, thickness {t:.2f}")
print(f"Points: {len(X)}   TE: upper ({xu[-1]:.6f}, {yu[-1]:.2e}), lower ({xl[-1]:.6f}, {yl[-1]:.2e})")
print(f"Leading point (min x): ({X.min():.6f}, {Y[X.argmin()]:.6f})")
i = np.argmax(yu - yl)
print(f"Max thickness: {(yu - yl)[i]:.4f} at x = {x[i]:.3f}")

# ---- Optional check against measured surface points (e.g. pressure taps) ----
if args.check:
    pts = []
    for line in Path(args.check).read_text().splitlines():
        s = line.strip()
        if not s or s[0] in "#vVzZ":
            continue
        try:
            pts.append([float(v) for v in s.split()[:2]])
        except ValueError:
            pass
    pts = np.array(pts)
    # dense outline for an accurate distance
    dense = np.column_stack([np.interp(np.linspace(0, len(X) - 1, 20000),
                                       np.arange(len(X)), c) for c in (X, Y)])
    d = np.array([np.min(np.hypot(*(dense - q).T)) for q in pts])
    print(f"Check vs {Path(args.check).name}: {len(pts)} points, "
          f"max distance {d.max():.2e} c, mean {d.mean():.2e} c "
          f"(worst at x = {pts[d.argmax(), 0]:.4f}, y = {pts[d.argmax(), 1]:.4f})")

# ---- Plot ----
fig, ax = plt.subplots(figsize=(10, 3.5))
ax.plot(X, Y, "-", lw=1.2, label=f"NACA {args.code} (x⁴ coeff. {args.te_coeff})")
ax.plot(x, yc, "--", lw=0.8, color="0.5", label="Camber line")
if args.check:
    ax.plot(pts[:, 0], pts[:, 1], "o", ms=3, mfc="none", color="C3", label="Measured points")
ax.axis("equal")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)
ax.set_title(f"NACA {args.code}")
fig.tight_layout()
fig.savefig(f"{name}.png", dpi=150)
print(f"Saved: {out}, {name}.png")
