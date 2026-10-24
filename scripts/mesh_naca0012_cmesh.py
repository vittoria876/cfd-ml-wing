import sys
import numpy as np
import gmsh

# ---- Parameters ----
R          = 100.0    # far-field radius around the TE [chords]
L_wake     = 100.0    # wake length behind the TE [chords]
n_surf     = 150      # points on each airfoil surface
n_normal   = 121      # points in the wall-normal direction
n_wake     = 101      # points along the wake
first_cell = 4.46e-6  # from yplus.py [m]
wake_first = 2e-3     # first cell length along the wake [m]

def growth_ratio(L, h, n_cells):
    """Ratio r so that n_cells cells, starting at size h, add up to length L."""
    lo, hi = 1.0 + 1e-9, 2.0
    for _ in range(200):
        r = 0.5 * (lo + hi)
        if h * (r**n_cells - 1) / (r - 1) > L:
            hi = r
        else:
            lo = r
    return r

r_normal = growth_ratio(R, first_cell, n_normal - 1)
r_wake   = growth_ratio(L_wake, wake_first, n_wake - 1)

gmsh.initialize()
gmsh.model.add("naca0012_cmesh")
geo = gmsh.model.geo

# ---- Airfoil ----
data = np.loadtxt("naca0012_tmr.dat")[:-1]     # drop the repeated TE point
pts = [geo.addPoint(x, y, 0) for x, y in data]
i_le = int(np.argmin(data[:, 0]))
te, le = pts[0], pts[i_le]
upper = geo.addSpline(pts[:i_le + 1])           # TE -> LE
lower = geo.addSpline(pts[i_le:] + [te])        # LE -> TE

# ---- Outer points ----
x_te = 1.0
p_top   = geo.addPoint(x_te,      R, 0)
p_front = geo.addPoint(x_te - R,  0, 0)
p_bot   = geo.addPoint(x_te,     -R, 0)
p_out0  = geo.addPoint(x_te + L_wake,  0, 0)
p_outT  = geo.addPoint(x_te + L_wake,  R, 0)
p_outB  = geo.addPoint(x_te + L_wake, -R, 0)

# ---- Lines (wall-normal lines start at the wall) ----
l_te_top = geo.addLine(te, p_top)
l_te_bot = geo.addLine(te, p_bot)
l_le     = geo.addLine(le, p_front)
wake     = geo.addLine(te, p_out0)
top      = geo.addLine(p_top, p_outT)
bot      = geo.addLine(p_bot, p_outB)
out_top  = geo.addLine(p_out0, p_outT)
out_bot  = geo.addLine(p_out0, p_outB)
arc_up   = geo.addCircleArc(p_top, te, p_front)
arc_lo   = geo.addCircleArc(p_front, te, p_bot)

# ---- Point distributions ----
tc = geo.mesh.setTransfiniteCurve
for c in (upper, lower):
    tc(c, n_surf, "Bump", 0.2)                 # clustered at LE and TE
for c in (arc_up, arc_lo):
    tc(c, n_surf)
for c in (l_te_top, l_te_bot, l_le, out_top, out_bot):
    tc(c, n_normal, "Progression", r_normal)   # first cell at the wall
for c in (wake, top, bot):
    tc(c, n_wake, "Progression", r_wake)       # fine near the TE

# ---- Four blocks, all counter-clockwise ----
loops = [
    [l_te_top, arc_up, -l_le, -upper],   # 1: above the airfoil
    [l_le, arc_lo, -l_te_bot, -lower],   # 2: below the airfoil
    [wake, out_top, -top, -l_te_top],    # 3: upper wake
    [l_te_bot, bot, -out_bot, -wake],    # 4: lower wake
]
surfs = []
for loop in loops:
    s = geo.addPlaneSurface([geo.addCurveLoop(loop)])
    geo.mesh.setTransfiniteSurface(s)
    geo.mesh.setRecombine(2, s)
    surfs.append(s)

# ---- Extrude one cell thick (OpenFOAM 2D) ----
geo.extrude([(2, s) for s in surfs], 0, 0, 1, numElements=[1], recombine=True)
geo.synchronize()

# ---- Sort boundary surfaces by position ----
eps = 1e-3
airfoil, farfield, front_back = [], [], []
for dim, tag in gmsh.model.getEntities(2):
    xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(dim, tag)
    if zmax - zmin < eps:                                   # z = 0 or z = 1
        front_back.append(tag)
    elif xmin > -0.01 and xmax < 1.01 and abs(ymin) < 0.1 and abs(ymax) < 0.1:
        airfoil.append(tag)
    elif (ymin > R - eps or ymax < -R + eps                 # top / bottom
          or xmin > x_te + L_wake - eps                     # outlet
          or (xmin < x_te - R + eps and ymax - ymin > 1)):  # front arcs
        farfield.append(tag)
    # anything else is an internal face between blocks

print(f"Surfaces found: airfoil {len(airfoil)}, farfield {len(farfield)}, "
      f"frontAndBack {len(front_back)}  (expected 2, 6, 8)")

gmsh.model.addPhysicalGroup(2, airfoil, name="airfoil")
gmsh.model.addPhysicalGroup(2, farfield, name="farfield")
gmsh.model.addPhysicalGroup(2, front_back, name="frontAndBack")
gmsh.model.addPhysicalGroup(3, [t for _, t in gmsh.model.getEntities(3)],
                            name="fluid")

# ---- Generate and save ----
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.model.mesh.generate(3)
gmsh.write("naca0012_cmesh.msh")

n_cells = 2*(n_surf - 1)*(n_normal - 1) + 2*(n_wake - 1)*(n_normal - 1)
print(f"Wall-normal growth ratio: {r_normal:.4f}")
print(f"Wake growth ratio:        {r_wake:.4f}")
print(f"Expected cells:           {n_cells}")

if "-nopopup" not in sys.argv:
    gmsh.fltk.run()
gmsh.finalize()
