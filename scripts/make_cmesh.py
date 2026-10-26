import argparse
import shutil
import numpy as np
from pathlib import Path

ap = argparse.ArgumentParser(description="Single-block C-grid around any airfoil")
ap.add_argument("--airfoil", required=True,
                help="coordinates file, order TE -> upper -> LE -> lower -> TE")
ap.add_argument("--case", required=True, help="case folder to write the mesh into")
ap.add_argument("--first-cell", type=float, default=4.46e-6,
                help="wall-normal first cell at refine = 1 [m]")
ap.add_argument("--refine", type=float, default=1.0,
                help="0.5 = coarse, 1 = medium, 2 = fine")
args = ap.parse_args()
f_r = args.refine

# ---- Parameters (medium values, scaled by the refinement factor) ----
R      = 100.0                  # far field: semicircle radius and half-height [chords]
L_wake = 100.0                  # wake length behind the TE [chords]
N_surf = 2 * round(75 * f_r)    # cells along each surface (kept even)
N_wake = round(100 * f_r)       # cells along the wake
N_norm = round(120 * f_r)       # cells from the wall / wake cut to the far field
first_cell = args.first_cell / f_r
h_surf = 1e-3 / f_r             # cell length along the surface at LE and TE [m]
h_wake = 1e-3 / f_r             # first wake cell length behind the TE [m]
h_out  = first_cell             # constant first cell along the wake (rectangular cells)
blend  = 1.0                    # distance over which grid lines turn from wall-normal to straight [m]
mesh_dir = Path(args.case) / "constant" / "polyMesh"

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

def geometric(L, h, n):
    """Node positions from 0 to L: n cells, first cell h, constant growth."""
    r = growth_ratio(L, h, n)
    cells = h * r ** np.arange(n)
    return np.concatenate([[0.0], np.cumsum(cells)]) * (L / cells.sum())

def two_sided(L, h, n):
    """Node positions from 0 to L: n cells, size h at both ends, symmetric."""
    half = geometric(L / 2, h, n // 2)
    return np.concatenate([half, L - half[-2::-1]])

def arc(p):
    return np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])

# ---- Airfoil from the coordinates file ----
xy = np.loadtxt(args.airfoil)
i_le = int(np.argmin(xy[:, 0]))
up_pts = xy[:i_le + 1][::-1]            # upper surface, LE -> TE
lo_pts = xy[i_le:]                      # lower surface, LE -> TE
s_up_d, s_lo_d = arc(up_pts), arc(lo_pts)
L_up, L_lo = s_up_d[-1], s_lo_d[-1]
te = 0.5 * (xy[0] + xy[-1])             # trailing edge point

def on_surface(s, s_d, pts):
    return np.column_stack([np.interp(s, s_d, pts[:, 0]), np.interp(s, s_d, pts[:, 1])])

# ---- Point distributions ----
sig_lo = two_sided(L_lo, h_surf, N_surf)           # arc from LE, lower surface
sig_up = two_sided(L_up, h_surf, N_surf)           # arc from LE, upper surface
d_w = geometric(L_wake, h_wake, N_wake)            # behind the TE
a_o = geometric(np.pi * R / 2, h_wake, N_surf)     # far-field arc, TE side -> front
xw = te[0] + d_w

# ---- Inner curve: lower wake -> lower surface -> LE -> upper surface -> upper wake ----
pin = np.vstack([
    np.column_stack([xw[:0:-1], np.full(N_wake, te[1])]),
    on_surface(sig_lo[::-1], s_lo_d, lo_pts),          # TE -> LE
    on_surface(sig_up[1:], s_up_d, up_pts),            # LE (excluded) -> TE
    np.column_stack([xw[1:], np.full(N_wake, te[1])]),
])

# ---- Outer curve: lower line -> front semicircle -> upper line ----
th_low = -np.pi / 2 - a_o / R
th_up = np.pi / 2 + a_o[N_surf - 1::-1] / R
pout = np.vstack([
    np.column_stack([xw[:0:-1], np.full(N_wake, te[1] - R)]),
    np.column_stack([te[0] + R * np.cos(th_low), te[1] + R * np.sin(th_low)]),
    np.column_stack([te[0] + R * np.cos(th_up), te[1] + R * np.sin(th_up)]),
    np.column_stack([xw[1:], np.full(N_wake, te[1] + R)]),
])

NI, NJ = len(pin), N_norm + 1
iTEl, iTEu = N_wake, N_wake + 2 * N_surf

# ---- First cell height along the C ----
h_i = np.full(NI, first_cell)
wake = np.r_[0:iTEl, iTEu + 1:NI]
h_i[wake] = first_cell * (h_out / first_cell) ** ((pin[wake, 0] - te[0]) / L_wake)

# ---- Surface normals ----
t = np.gradient(pin, axis=0)
n = np.column_stack([-t[:, 1], t[:, 0]])
n /= np.linalg.norm(n, axis=1)[:, None]

# ---- Wall-normal start only away from the TE ----
dist_te = np.zeros(NI)                                   # arc distance from the TE
dist_te[iTEl:iTEl + N_surf + 1] = L_lo - sig_lo[::-1]    # lower surface, TE -> LE
dist_te[iTEl + N_surf:iTEu + 1] = L_up - sig_up          # upper surface, LE -> TE
g = np.clip((dist_te - 0.1) / 0.3, 0.0, 1.0)
g = g * g * (3 - 2 * g)                                  # smooth step from 0 to 1

# ---- Grid lines ----
P = np.zeros((NI, NJ, 2))
for i in range(NI):
    v = pout[i] - pin[i]
    L = np.hypot(*v)
    e = v / L
    d = geometric(L, h_i[i], N_norm)
    w = 1.0 - g[i] * np.exp(-d / blend)      # 0 = along the normal, 1 = straight line
    P[i] = pin[i] + d[:, None] * ((1 - w)[:, None] * n[i] + w[:, None] * e)
    P[i, -1] = pout[i]

# ---- Quality check before writing ----
a, bb, c, dd = P[:-1, :-1], P[1:, :-1], P[1:, 1:], P[:-1, 1:]
def cross(p, q):
    return p[..., 0] * q[..., 1] - q[..., 0] * p[..., 1]
A = 0.5 * (cross(a, bb) + cross(bb, c) + cross(c, dd) + cross(dd, a))
centre = 0.25 * (a + bb + c + dd)
if A.min() <= 0:
    bad = centre[A <= 0]
    print(f"ERROR: {len(bad)} inverted cells, mesh NOT written. Some locations (x, y):")
    for x, y in bad[:: max(1, len(bad) // 10)]:
        print(f"   ({x:.4f}, {y:.4f})")
    raise SystemExit

def ratio(p, q):
    r = p / q
    return np.minimum(r, 1 / r)
ri = ratio(A[:-1, :], A[1:, :])
rj = ratio(A[:, :-1], A[:, 1:])
rw = ratio(A[:N_wake, 0], A[NI - 2 - np.arange(N_wake), 0])
ki = np.unravel_index(ri.argmin(), ri.shape)
kj = np.unravel_index(rj.argmin(), rj.shape)
worst = min(ri.min(), rj.min(), rw.min())
loc = centre[ki] if ri.min() <= rj.min() else centre[kj]

# ---- Node numbering (merge the wake cut and the TE) ----
nid = -np.ones((NI, NJ), dtype=int)
count = 0
for j in range(NJ):
    for i in range(NI):
        if j == 0 and i >= iTEu:
            nid[i, j] = nid[NI - 1 - i, 0]
        else:
            nid[i, j] = count
            count += 1
Np = count
pts = np.zeros((Np, 2))
pts[nid.ravel()] = P.reshape(-1, 2)

# ---- Faces ----
def side(p, q):
    return (p, q, q + Np, p + Np)

nci = NI - 1
internal = []
for j in range(N_norm):
    for i in range(nci):
        cid = j * nci + i
        n00, n10, n11, n01 = nid[i, j], nid[i + 1, j], nid[i + 1, j + 1], nid[i, j + 1]
        if i < nci - 1:
            internal.append((cid, cid + 1, side(n10, n11)))
        if j < N_norm - 1:
            internal.append((cid, cid + nci, side(n11, n01)))
        if j == 0 and i < N_wake:
            internal.append((cid, nci - 1 - i, side(n00, n10)))
internal.sort(key=lambda x: (x[0], x[1]))

airfoil = [(i, side(nid[i, 0], nid[i + 1, 0])) for i in range(iTEl, iTEu)]
jt = N_norm - 1
farfield = ([(jt * nci + i, side(nid[i + 1, NJ - 1], nid[i, NJ - 1])) for i in range(nci)]
            + [(j * nci, side(nid[0, j + 1], nid[0, j])) for j in range(N_norm)]
            + [(j * nci + nci - 1, side(nid[NI - 1, j], nid[NI - 1, j + 1]))
               for j in range(N_norm)])
front_back = []
for j in range(N_norm):
    for i in range(nci):
        cid = j * nci + i
        n00, n10, n11, n01 = nid[i, j], nid[i + 1, j], nid[i + 1, j + 1], nid[i, j + 1]
        front_back.append((cid, (n00, n01, n11, n10)))
        front_back.append((cid, (n00 + Np, n10 + Np, n11 + Np, n01 + Np)))

# ---- Write constant/polyMesh ----
if mesh_dir.exists():
    shutil.rmtree(mesh_dir)
mesh_dir.mkdir(parents=True)

def header(cls, obj):
    return ("FoamFile\n{\n    version 2.0;\n    format  ascii;\n"
            f"    class   {cls};\n    location \"constant/polyMesh\";\n"
            f"    object  {obj};\n}}\n\n")

def write_list(name, cls, items):
    body = f"{len(items)}\n(\n" + "\n".join(items) + "\n)\n"
    (mesh_dir / name).write_text(header(cls, name) + body)

points = ([f"({x:.12g} {y:.12g} 0)" for x, y in pts]
          + [f"({x:.12g} {y:.12g} 1)" for x, y in pts])
patches = [("airfoil", "wall", airfoil), ("farfield", "patch", farfield),
           ("frontAndBack", "empty", front_back)]
all_faces = [fc for _, _, fc in internal] + [fc for _, _, lst in patches for _, fc in lst]
owners = [o for o, _, _ in internal] + [o for _, _, lst in patches for o, _ in lst]

write_list("points", "vectorField", points)
write_list("faces", "faceList", [f"4({a_} {b_} {c_} {d_})" for a_, b_, c_, d_ in all_faces])
write_list("owner", "labelList", [str(o) for o in owners])
write_list("neighbour", "labelList", [str(nb) for _, nb, _ in internal])

entries, start = [], len(internal)
for name, typ, lst in patches:
    group = {"wall": "\n        inGroups        1(wall);",
             "empty": "\n        inGroups        1(empty);"}.get(typ, "")
    entries.append(f"    {name}\n    {{\n        type            {typ};{group}\n"
                   f"        nFaces          {len(lst)};\n        startFace       {start};\n    }}")
    start += len(lst)
(mesh_dir / "boundary").write_text(header("polyBoundaryMesh", "boundary")
                                   + f"{len(patches)}\n(\n" + "\n".join(entries) + "\n)\n")

print(f"Airfoil: {args.airfoil}   upper length {L_up:.4f} c, lower length {L_lo:.4f} c")
print(f"Cells: {A.size}   points: {2 * Np}   internal faces: {len(internal)}")
print(f"First cell: {first_cell:.2e} m   smallest cell area: {A.min():.3e} m2 (all positive)")
print(f"Worst neighbour size ratio: {worst:.3f} at ({loc[0]:.3f}, {loc[1]:.3f})"
      f"   (1 = equal; aim for > 0.5)")
print(f"Neighbour pairs with ratio < 0.5: {np.sum(ri < 0.5) + np.sum(rj < 0.5) + np.sum(rw < 0.5)}")
print(f"Written: {mesh_dir}")
