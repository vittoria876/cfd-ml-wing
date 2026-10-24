import numpy as np
from pathlib import Path

# ---- Parameters ----
R, L_wake  = 100.0, 100.0   # far-field radius around TE, wake length [chords]
x_split    = 0.3            # where each surface is split into two blocks
N_front, N_rear = 60, 90    # cells along the surface: LE->split, split->TE
N_normal, N_wake = 120, 100 # cells wall-normal, cells along the wake
first_cell = 4.46e-6        # wall-normal first cell, from yplus.py [m]
h_le = 1e-3                 # cell length along the surface at the LE [m]
h_te = 1e-3                 # cell length at the TE and first wake cell [m]
case = Path("../cases/naca0012")

def growth_ratio(L, h, n):
    """Ratio r so that n cells, starting at size h, add up to length L."""
    lo, hi = 1.0 + 1e-12, 2.0
    for _ in range(200):
        r = 0.5 * (lo + hi)
        if h * (r**n - 1) / (r - 1) > L:
            hi = r
        else:
            lo = r
    return r

def length(p):
    return np.sum(np.hypot(*np.diff(p, axis=0).T))

# ---- Airfoil points: TE -> upper -> LE -> lower ----
data = np.loadtxt("naca0012_tmr.dat")[:-1]
i_le = int(np.argmin(data[:, 0]))
iu = int(np.argmin(np.abs(data[:i_le + 1, 0] - x_split)))          # upper split
il = i_le + int(np.argmin(np.abs(data[i_le:, 0] - x_split)))       # lower split

# ---- Gradings (blockMesh uses last cell / first cell) ----
E_n = growth_ratio(R, first_cell, N_normal) ** (N_normal - 1)
r_f = growth_ratio(length(data[iu:i_le + 1]), h_le, N_front)
E_f = r_f ** (N_front - 1)                       # grows away from LE
r_r = growth_ratio(length(data[:iu + 1]), h_te, N_rear)
E_r = 1.0 / r_r ** (N_rear - 1)                  # shrinks toward TE
E_w = growth_ratio(L_wake, h_te, N_wake) ** (N_wake - 1)

# ---- Vertices (z = 0, then the same +12 at z = 1) ----
te, le, us, ls = data[0], data[i_le], data[iu], data[il]
ya = np.sqrt(R**2 - (us[0] - 1.0)**2)            # split point on the far-field arc
v2d = [te, le, us, ls,
       (1 - R, 0), (us[0], ya), (ls[0], -ya),
       (1, R), (1, -R),
       (1 + L_wake, 0), (1 + L_wake, R), (1 + L_wake, -R)]
# indices: 0 TE, 1 LE, 2 Us, 3 Ls, 4 front, 5 Au, 6 Al,
#          7 top, 8 bot, 9 out0, 10 outT, 11 outB

def p3(p, z):
    return f"({p[0]:.10f} {p[1]:.10f} {z})"

vertices = [p3(p, 0) for p in v2d] + [p3(p, 1) for p in v2d]

# ---- Curved edges ----
th = np.arctan2(ya, us[0] - 1.0)                 # angle of Au seen from TE
def arc_mid(a):
    return (1 + R * np.cos(a), R * np.sin(a))

edges = []
for z, o in ((0, 0), (1, 12)):
    def spline(a, b, pts):
        inner = " ".join(p3(p, z) for p in pts)
        edges.append(f"spline {a+o} {b+o} ({inner})")
    spline(1, 2, data[iu + 1:i_le][::-1])        # LE -> Us (upper)
    spline(2, 0, data[1:iu][::-1])               # Us -> TE (upper)
    spline(1, 3, data[i_le + 1:il])              # LE -> Ls (lower)
    spline(3, 0, data[il + 1:])                  # Ls -> TE (lower)
    for a, b, ang in ((4, 5, (np.pi + th) / 2), (5, 7, (th + np.pi / 2) / 2),
                      (4, 6, (-np.pi - th) / 2), (6, 8, (-th - np.pi / 2) / 2)):
        edges.append(f"arc {a+o} {b+o} {p3(arc_mid(ang), z)}")

# ---- Blocks ----
def hex_(v, n, g):
    top = " ".join(str(i + 12) for i in v)
    return (f"hex ({' '.join(map(str, v))} {top}) ({n[0]} {n[1]} 1) "
            f"simpleGrading ({g[0]:.6g} {g[1]:.6g} 1)")

blocks = [
    hex_((1, 2, 5, 4),  (N_front, N_normal), (E_f, E_n)),  # 1 upper front
    hex_((2, 0, 7, 5),  (N_rear,  N_normal), (E_r, E_n)),  # 2 upper rear
    hex_((1, 4, 6, 3),  (N_normal, N_front), (E_n, E_f)),  # 3 lower front
    hex_((3, 6, 8, 0),  (N_normal, N_rear),  (E_n, E_r)),  # 4 lower rear
    hex_((0, 9, 10, 7), (N_wake,  N_normal), (E_w, E_n)),  # 5 upper wake
    hex_((0, 8, 11, 9), (N_normal, N_wake),  (E_n, E_w)),  # 6 lower wake
]

# ---- Boundaries ----
def faces(quads):
    return " ".join(f"({' '.join(map(str, q))})" for q in quads)

airfoil  = [(1, 2, 14, 13), (2, 0, 12, 14), (1, 3, 15, 13), (3, 0, 12, 15)]
farfield = [(4, 5, 17, 16), (5, 7, 19, 17), (4, 6, 18, 16), (6, 8, 20, 18),
            (7, 10, 22, 19), (8, 11, 23, 20), (9, 10, 22, 21), (9, 11, 23, 21)]
bottom   = [(1, 2, 5, 4), (2, 0, 7, 5), (1, 4, 6, 3), (3, 6, 8, 0),
            (0, 9, 10, 7), (0, 8, 11, 9)]
front_back = bottom + [tuple(i + 12 for i in q) for q in bottom]

nl = "\n    "
text = f"""FoamFile
{{
    version 2.0;
    format  ascii;
    class   dictionary;
    object  blockMeshDict;
}}

scale 1;

vertices
(
    {nl.join(vertices)}
);

blocks
(
    {nl.join(blocks)}
);

edges
(
    {nl.join(edges)}
);

boundary
(
    airfoil      {{ type wall;  faces ({faces(airfoil)}); }}
    farfield     {{ type patch; faces ({faces(farfield)}); }}
    frontAndBack {{ type empty; faces ({faces(front_back)}); }}
);
"""

(case / "system").mkdir(parents=True, exist_ok=True)
(case / "system" / "blockMeshDict").write_text(text)

n_cells = 2 * (N_front + N_rear) * N_normal + 2 * N_wake * N_normal
print(f"Split points: upper x = {us[0]:.4f}, lower x = {ls[0]:.4f}")
print(f"Gradings: normal {E_n:.3g}, front {E_f:.3g}, rear {E_r:.3g}, wake {E_w:.3g}")
print(f"Expected cells: {n_cells}")
print(f"Written: {case / 'system' / 'blockMeshDict'}")
